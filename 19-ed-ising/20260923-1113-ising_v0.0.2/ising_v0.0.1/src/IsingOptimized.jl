# =============================================================================
#  ising_v0.0.1: Optimized Target-Partitioned Exact-L for 3D Ising Model
#  Migrating alpha-branch memory-governed & partition-by-target architecture
# =============================================================================
module IsingOptimized

using LinearAlgebra, SparseArrays, Printf
import Arpack
using FuzzySphereLDiag

const J = FuzzySphereLDiag.JScheme

export TargetPartitionedOperator, ising_solve_optimized

struct ChannelBlock
    offset::Int
    dim::Int
    tasks::Vector{J.Task}
    diag::Union{Nothing, Tuple{Float64, Matrix{Float64}, Matrix{Float64}}}
    flops::Float64
end

struct TargetPartitionedOperator <: AbstractMatrix{Float64}
    sector::J.Sector
    thread_channels::Vector{Vector{ChannelBlock}}
    tmps::Vector{Vector{Float64}}
end

Base.size(op::TargetPartitionedOperator) = (op.sector.dim, op.sector.dim)
Base.size(op::TargetPartitionedOperator, i::Int) = (i <= 2 ? op.sector.dim : 1)
Base.eltype(::TargetPartitionedOperator) = Float64
LinearAlgebra.ishermitian(::TargetPartitionedOperator) = true

function TargetPartitionedOperator(sector::J.Sector; nthreads = Threads.nthreads())
    tasks_by_offset = Dict{Int, Vector{J.Task}}()
    for t in sector.tasks
        push!(get!(Vector{J.Task}, tasks_by_offset, t.out_off), t)
    end
    
    diag_by_offset = Dict{Int, Tuple{Float64, Matrix{Float64}, Matrix{Float64}}}()
    for (off, scalar, wp, wm) in sector.diagonal
        diag_by_offset[off] = (scalar, wp, wm)
    end
    
    blocks = ChannelBlock[]
    for ch in sector.channels
        n_minus, Jp, Jm, mp, mm = ch
        off = sector.offset[(n_minus, Jp, Jm)]
        dim_ch = mp * mm
        ch_tasks = get(tasks_by_offset, off, J.Task[])
        ch_diag = get(diag_by_offset, off, nothing)
        
        f_task = isempty(ch_tasks) ? 0.0 : sum(size(t.rm, 1) * size(t.rp, 2) * (size(t.rm, 2) + size(t.rp, 1)) for t in ch_tasks)
        f_diag = ch_diag === nothing ? 0.0 : Float64(2 * mp * mm * (mp + mm))
        push!(blocks, ChannelBlock(off, dim_ch, ch_tasks, ch_diag, f_task + f_diag))
    end
    
    thread_channels = [ChannelBlock[] for _ in 1:nthreads]
    thread_flops = zeros(Float64, nthreads)
    sort!(blocks, by = b -> b.flops, rev = true)
    for b in blocks
        min_idx = argmin(thread_flops)
        push!(thread_channels[min_idx], b)
        thread_flops[min_idx] += b.flops
    end
    
    max_tmp = isempty(sector.tasks) ? 1 : maximum(size(t.rm, 1) * size(t.rp, 2) for t in sector.tasks)
    tmps = [zeros(Float64, max_tmp + 64) for _ in 1:nthreads]
    
    return TargetPartitionedOperator(sector, thread_channels, tmps)
end

function LinearAlgebra.mul!(y::AbstractVector{Float64}, op::TargetPartitionedOperator, x::AbstractVector{Float64})
    length(x) == length(y) == op.sector.dim || throw(DimensionMismatch())
    nthreads = length(op.thread_channels)
    
    Threads.@threads :static for w in 1:nthreads
        tmp = op.tmps[w]
        for ch_block in op.thread_channels[w]
            off = ch_block.offset
            dim_ch = ch_block.dim
            
            y_slice = view(y, off + 1 : off + dim_ch)
            fill!(y_slice, 0.0)
            
            for task in ch_block.tasks
                a, b = size(task.rp)
                c, d = size(task.rm)
                T = reshape(view(tmp, 1 : c * b), c, b)
                J._left_mul!(T, task.rm, x, task.in_off, b, d)
                J._right_mul!(y, task.out_off, T, task.rp, task.coef, a, b, c)
            end
            
            if ch_block.diag !== nothing
                scalar, wp, wm = ch_block.diag
                mp, mm = size(wp, 1), size(wm, 1)
                X = reshape(view(x, off + 1 : off + dim_ch), mm, mp)
                Y = reshape(y_slice, mm, mp)
                Y .+= scalar .* X
                mul!(Y, wm, X, 1.0, 1.0)
                mul!(Y, X, wp, 1.0, 1.0)
            end
        end
    end
    return y
end

function ising_solve_optimized(sector::J.Sector; k = 2, tol = 1e-9, v0 = nothing)
    op = TargetPartitionedOperator(sector)
    kwargs = v0 === nothing ? (;) : (; v0 = v0 ./ norm(v0))
    values, _ = Arpack.eigs(op; nev = k, which = :SR, tol = tol,
                            ncv = min(sector.dim - 1, max(20, 20 * k)),
                            maxiter = 3000, kwargs...)
    return sort(real.(values))
end

end # module
