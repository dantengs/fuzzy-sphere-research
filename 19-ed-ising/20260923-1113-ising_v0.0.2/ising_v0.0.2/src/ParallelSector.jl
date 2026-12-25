# =============================================================================
#  ising_v0.0.2: Sharded-Cache Stage 1 (Sector & Recoupling) + Stage 3 Matvec
#  Migrated from alpha_0.2.0 Sharded Concurrent Cache Architecture
# =============================================================================
module ParallelSector

using LinearAlgebra, SparseArrays, Printf
import Arpack
using FuzzySphereLDiag

const J = FuzzySphereLDiag.JScheme

export parallel_sector, TargetPartitionedOperator, ising_solve_optimized

"""64-shard concurrent cache with fine-grained independent locks (from alpha_0.2.0)."""
struct ShardedCache{K,V}
    shards::NTuple{64, Dict{K, V}}
    locks::NTuple{64, ReentrantLock}
end

function ShardedCache{K,V}() where {K,V}
    ShardedCache(ntuple(_ -> Dict{K,V}(), 64),
                 ntuple(_ -> ReentrantLock(), 64))
end

@inline function get_sharded!(f::F, cache::ShardedCache{K,V}, key::K) where {F,K,V}
    shard = (Int(mod(hash(key), UInt(64)))) + 1
    dict = cache.shards[shard]
    lock(cache.locks[shard]) do
        get!(f, dict, key)
    end
end

"""Thread-local stretched RME calculation without global lock."""
@inline function thread_stretched(orb::J.Orbit, terms, n_in, two_J, n_out, two_Jp, two_k)
    abs(two_Jp - two_J) <= two_k <= two_Jp + two_J || return nothing
    hw_in = get(J.hw(orb, n_in), two_J, nothing)
    hw_out = get(J.hw(orb, n_out), two_Jp, nothing)
    (hw_in === nothing || hw_out === nothing) && return nothing
    op = J.block_operator(orb, terms, n_in, two_J, n_out, two_Jp)
    matrix = hw_out' * (op * hw_in)
    c = J.cg(two_J, two_J, two_k, two_Jp - two_J, two_Jp, two_Jp)
    return matrix .* (sqrt(two_Jp + 1.0) / c)
end

"""
Construct Sector with 100% Data-Race-Free partitioned task collection.
"""
function parallel_sector(N::Int, h::Float64, ps_pot::Vector{Float64}, L::Int, z2::Int;
                         nthreads = Threads.nthreads())
    LinearAlgebra.BLAS.set_num_threads(1)
    
    orb = J.Orbit(N)
    for n in 0:N
        J.hw(orb, n)
    end
    
    two_L = 2L
    channels = NTuple{5,Int}[]
    offset = Dict{NTuple{3,Int},Int}()
    position = 0
    start = z2 > 0 ? 0 : 1
    
    for n_minus in start:2:N
        plus = J.multiplets(orb, N - n_minus)
        minus = J.multiplets(orb, n_minus)
        for (two_Jp, mult_p) in sort(collect(plus); by = first)
            for (two_Jm, mult_m) in sort(collect(minus); by = first)
                abs(two_Jp - two_Jm) <= two_L <= two_Jp + two_Jm || continue
                push!(channels, (n_minus, two_Jp, two_Jm, mult_p, mult_m))
                offset[(n_minus, two_Jp, two_Jm)] = position
                position += mult_p * mult_m
            end
        end
    end
    dim = position

    # Pseudopotential couplings
    pm_channels = Tuple((2 * (N - 1 - l), 2.0 * ps_pot[l+1])
                        for l in 0:length(ps_pot)-1
                        if iseven(l) && ps_pot[l+1] != 0.0)
    c_lambda = isempty(pm_channels) ? Dict{Int,Float64}() :
               J.pandya_coefficients(N, pm_channels)
               
    ff_channels = Tuple((2 * (N - 1 - l), ps_pot[l+1])
                        for l in 0:length(ps_pot)-1
                        if isodd(l) && ps_pot[l+1] != 0.0)

    # 1. Diagonal Evaluation
    diagonal = Vector{Tuple{Int,Float64,Matrix{Float64},Matrix{Float64}}}(undef, length(channels))
    for idx in eachindex(channels)
        (n_minus, two_Jp, two_Jm, mult_p, mult_m) = channels[idx]
        n_plus = N - n_minus
        scalar = -h * (n_plus - n_minus)
        w_plus = zeros(mult_p, mult_p)
        w_minus = zeros(mult_m, mult_m)
        for (two_J0, weight) in ff_channels
            w_plus .+= weight .* J.pair_scalar(orb, n_plus, two_Jp, two_J0)
            w_minus .+= weight .* J.pair_scalar(orb, n_minus, two_Jm, two_J0)
        end
        diagonal[idx] = (offset[(n_minus, two_Jp, two_Jm)], scalar, w_plus, w_minus)
    end

    # 2. Parallel Two-Body Task Generation (Per-item task vector, 100% race-free)
    by_n = Dict{Int,Vector{NTuple{5,Int}}}()
    for channel in channels
        push!(get!(() -> NTuple{5,Int}[], by_n, channel[1]), channel)
    end
    
    shared_rme_cache = ShardedCache{NTuple{4,Int}, Union{Matrix{Float64},Nothing}}()
    
    cross_items = Tuple{Int, NTuple{5,Int}}[]
    for (n_minus, group) in by_n
        for out_ch in group
            push!(cross_items, (n_minus, out_ch))
        end
    end
    
    tasks_cross = [J.Task[] for _ in eachindex(cross_items)]
    
    Threads.@threads :dynamic for idx in eachindex(cross_items)
        (n_minus, out_ch) = cross_items[idx]
        tasks_list = tasks_cross[idx]
        
        group = by_n[n_minus]
        n_plus = N - n_minus
        _, Jp_o, Jm_o, _, _ = out_ch
        
        for in_ch in group
            _, Jp_i, Jm_i, _, _ = in_ch
            for (two_lam, c) in c_lambda
                (abs(Jp_o - Jp_i) <= two_lam && abs(Jm_o - Jm_i) <= two_lam) || continue
                
                key_plus = (n_plus, two_lam, Jp_o, Jp_i)
                r_plus = get_sharded!(shared_rme_cache, key_plus) do
                    thread_stretched(orb, J.t_terms(orb.N, two_lam, Jp_o - Jp_i),
                                     n_plus, Jp_i, n_plus, Jp_o, two_lam)
                end
                r_plus === nothing && continue
                
                key_minus = (n_minus, two_lam, Jm_o, Jm_i)
                r_minus = get_sharded!(shared_rme_cache, key_minus) do
                    thread_stretched(orb, J.t_terms(orb.N, two_lam, Jm_o - Jm_i),
                                     n_minus, Jm_i, n_minus, Jm_o, two_lam)
                end
                r_minus === nothing && continue
                
                coefficient = c * J.scalar_coef(Jp_o, Jm_o, Jp_i, Jm_i, two_L, two_lam)
                abs(coefficient) * maximum(abs, r_plus) * maximum(abs, r_minus) < 1e-14 && continue
                
                push!(tasks_list, J.Task(offset[out_ch[1:3]], offset[in_ch[1:3]],
                                         coefficient, r_plus, r_minus))
            end
        end
    end

    # 3. Parallel Pair-Hopping Tasks (Per-channel task vector, 100% race-free)
    tasks_pair = [J.Task[] for _ in eachindex(channels)]
    shared_pair_cache = ShardedCache{NTuple{5,Int}, Union{Matrix{Float64},Nothing}}()
    
    Threads.@threads :dynamic for idx in eachindex(channels)
        in_ch = channels[idx]
        tasks_list = tasks_pair[idx]
        
        n_minus_i, Jp_i, Jm_i, _, _ = in_ch
        for (two_J0, weight) in ff_channels
            d_hop = J.pair_hop_coefficient(N, two_J0)
            for direction in (-2, 2)
                n_minus_o = n_minus_i + direction
                0 <= n_minus_o <= N || continue
                n_plus_i = N - n_minus_i
                
                for out_ch in get(by_n, n_minus_o, NTuple{5,Int}[])
                    _, Jp_o, Jm_o, _, _ = out_ch
                    (abs(Jp_o - Jp_i) <= two_J0 && abs(Jm_o - Jm_i) <= two_J0) || continue
                    
                    if direction == -2
                        r_plus = get_sharded!(shared_pair_cache, (n_plus_i + 2, two_J0, Jp_o, Jp_i, 1)) do
                            thread_stretched(orb, J.pair_create_terms(orb.N, two_J0, Jp_o - Jp_i),
                                             n_plus_i, Jp_i, n_plus_i + 2, Jp_o, two_J0)
                        end
                        r_minus = get_sharded!(shared_pair_cache, (n_minus_i, two_J0, Jm_o, Jm_i, 2)) do
                            thread_stretched(orb, J.pair_y_terms(orb.N, two_J0, Jm_o - Jm_i),
                                             n_minus_i, Jm_i, n_minus_i - 2, Jm_o, two_J0)
                        end
                    else
                        r_plus = get_sharded!(shared_pair_cache, (n_plus_i, two_J0, Jp_o, Jp_i, 2)) do
                            thread_stretched(orb, J.pair_y_terms(orb.N, two_J0, Jp_o - Jp_i),
                                             n_plus_i, Jp_i, n_plus_i - 2, Jp_o, two_J0)
                        end
                        r_minus = get_sharded!(shared_pair_cache, (n_minus_i + 2, two_J0, Jm_o, Jm_i, 1)) do
                            thread_stretched(orb, J.pair_create_terms(orb.N, two_J0, Jm_o - Jm_i),
                                             n_minus_i, Jm_i, n_minus_i + 2, Jm_o, two_J0)
                        end
                    end
                    
                    (r_plus === nothing || r_minus === nothing) && continue
                    
                    coefficient = -weight * d_hop * J.scalar_coef(Jp_o, Jm_o, Jp_i, Jm_i, two_L, two_J0)
                    abs(coefficient) * maximum(abs, r_plus) * maximum(abs, r_minus) < 1e-14 && continue
                    
                    push!(tasks_list, J.Task(offset[out_ch[1:3]], offset[in_ch[1:3]],
                                             coefficient, r_plus, r_minus))
                end
            end
        end
    end
    
    # Fast reduction
    all_tasks = J.Task[]
    for list in tasks_cross
        append!(all_tasks, list)
    end
    for list in tasks_pair
        append!(all_tasks, list)
    end

    return J.Sector(N, h, L, z2, dim, channels, offset, diagonal, all_tasks)
end

include("../../ising_v0.0.1/src/IsingOptimized.jl")
using .IsingOptimized: TargetPartitionedOperator, ising_solve_optimized

end # module
