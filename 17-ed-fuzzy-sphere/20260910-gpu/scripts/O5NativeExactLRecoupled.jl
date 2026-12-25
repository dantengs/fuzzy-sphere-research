module O5NativeExactLRecoupled

"""Fast paper-native exact-L assembly for the six-flavour O(5) Hamiltonian.

The audited implementation in `O5NativeExactLFullCPU.jl` expands every
balanced-tree state in magnetic quantum numbers.  This module is an
independent production candidate which contracts the same reduced matrix
elements directly up the balanced tree with Wigner 9j symbols.  Candidate
state pairs are selected by exact spectator signatures and matrices are
accumulated as sparse triplets; no M-scheme basis or dense many-body matrix is
constructed.
"""

using LinearAlgebra
using SparseArrays

include(joinpath(@__DIR__, "O5NativeExactLFullCPU.jl"))
using .O5NativeExactLFullCPU

const C = O5NativeExactLFullCPU
const J = C.J
const NF = C.NFLAVOURS
const EXPECTED_DIMENSIONS = Dict(4 => 20, 6 => 284, 7 => 1456,
                                 8 => 10442, 9 => 75622)
const DROP_TOL = 1.0e-14
const HERMITICITY_TOL = 2.0e-11

export build_native_exact_l_recoupled, recoupled_angular_factor,
       clear_recoupling_caches!

mutable struct _Triplets
    rows::Vector{Int}
    cols::Vector{Int}
    vals::Vector{Float64}
end
_Triplets() = _Triplets(Int[], Int[], Float64[])

@inline function _push!(t::_Triplets, i::Int, j::Int, v::Float64)
    abs(v) < DROP_TOL && return nothing
    push!(t.rows, i); push!(t.cols, j); push!(t.vals, v)
    return nothing
end

const _NODE_CACHE = Dict{NTuple{9,Int},Float64}()
# Kept only as a public diagnostic counter/clear target.  Full six-leaf path
# keys had essentially no reuse before N=8 and retained 1.36 million large
# tuple keys at N=7.  The useful reusable objects are the five node 9j factors.
const _ANGULAR_CACHE = Dict{Any,Float64}()

function clear_recoupling_caches!()
    empty!(_NODE_CACHE)
    empty!(_ANGULAR_CACHE)
    return nothing
end

@inline function _node_factor(jli::Int, jri::Int, jin::Int,
    kl::Int, kr::Int, kop::Int, jlo::Int, jro::Int, jout::Int)
    key = (jli, jri, jin, kl, kr, kop, jlo, jro, jout)
    return get!(_NODE_CACHE, key) do
        sqrt((jin + 1.0) * (jout + 1.0) * (kop + 1.0)) *
        J.ninej(jli, jri, jin, kl, kr, kop, jlo, jro, jout)
    end
end

"""Angular coefficient with all active leaf RMEs factored out.

`leaf_ranks` and `node_ranks` use doubled angular momenta.  The latter are in
the order `(k12,k34,k1234,k56,kroot)`.  `active_mask` distinguishes a physical
rank-zero tensor from an exact identity spectator; only the latter has reduced
matrix element `sqrt(2j+1)`.  The returned coefficient is for the *normalised*
coupled operator; callers apply the scalar-dot factor
`(-1)^k sqrt(2k+1)` when appropriate.
"""
function recoupled_angular_factor(out::C.NativeBasisState,
    input::C.NativeBasisState, leaf_ranks::NTuple{NF,Int},
    node_ranks::NTuple{5,Int}, active_mask::NTuple{NF,Bool})
    value = begin
        leaf = ntuple(NF) do f
            if !active_mask[f]
                out.two_j[f] == input.two_j[f] ? sqrt(out.two_j[f] + 1.0) : 0.0
            else
                1.0
            end
        end
        any(iszero, leaf) && return 0.0

        ji, jo = input.two_j, out.two_j
        ci, co = input.couplings, out.couplings
        k12, k34, k1234, k56, kroot = node_ranks

        r12 = _node_factor(ji[1], ji[2], ci[1], leaf_ranks[1],
            leaf_ranks[2], k12, jo[1], jo[2], co[1]) * leaf[1] * leaf[2]
        r12 == 0.0 && return 0.0
        r34 = _node_factor(ji[3], ji[4], ci[2], leaf_ranks[3],
            leaf_ranks[4], k34, jo[3], jo[4], co[2]) * leaf[3] * leaf[4]
        r34 == 0.0 && return 0.0
        r1234 = _node_factor(ci[1], ci[2], ci[3], k12, k34, k1234,
            co[1], co[2], co[3]) * r12 * r34
        r1234 == 0.0 && return 0.0
        r56 = _node_factor(ji[5], ji[6], ci[4], leaf_ranks[5],
            leaf_ranks[6], k56, jo[5], jo[6], co[4]) * leaf[5] * leaf[6]
        r56 == 0.0 && return 0.0
        two_Li = 0
        two_Lo = 0
        root = _node_factor(ci[3], ci[4], two_Li, k1234, k56,
            kroot, co[3], co[4], two_Lo) * r1234 * r56
        root / sqrt(two_Lo + 1.0)
    end
    return value
end

@inline _contains(pair::Tuple{Int,Int}, f::Int) = pair[1] == f || pair[2] == f

function _cross_rank_profile(pair::Tuple{Int,Int}, two_k::Int)
    leaf = ntuple(f -> _contains(pair, f) ? two_k : 0, NF)
    mask = ntuple(f -> _contains(pair, f), NF)
    countin(indices) = Int(_contains(pair, first(indices))) +
                       Int(_contains(pair, last(indices)))
    # A subtree containing one active tensor carries k; the LCA containing
    # both carries the final scalar rank zero.
    subrank(indices) = countin(indices) == 1 ? two_k : 0
    k12 = subrank(1:2)
    k34 = subrank(3:4)
    n1234 = Int(pair[1] <= 4) + Int(pair[2] <= 4)
    k1234 = n1234 == 1 ? two_k : 0
    k56 = subrank(5:6)
    return leaf, (k12, k34, k1234, k56, 0), mask
end

function _transfer_distinct_profile(pair::Tuple{Int,Int}, two_j::Int,
    two_K::Int)
    pair == (1, 2) || pair == (3, 4) ||
        error("unsupported distinct transfer pair $pair")
    leaf = ntuple(f -> f == pair[1] || f == pair[2] ? two_j :
                       f == 6 ? two_K : 0, NF)
    mask = ntuple(f -> f == pair[1] || f == pair[2] || f == 6, NF)
    return leaf, (pair == (1,2) ? two_K : 0,
                  pair == (3,4) ? two_K : 0, two_K, two_K, 0), mask
end

function _transfer_same_profile(two_K::Int)
    leaf = ntuple(f -> f == 5 || f == 6 ? two_K : 0, NF)
    mask = ntuple(f -> f == 5 || f == 6, NF)
    return leaf, (0, 0, 0, 0, 0), mask
end

@inline function _tensor_triangle_allowed(two_jo::Int, two_ji::Int,
    two_k::Int)
    return abs(two_jo - two_ji) <= two_k <= two_jo + two_ji &&
           iseven(two_jo + two_ji + two_k)
end

"""Cheap complete row-triangle prefilter for the five recursive 9j nodes."""
@inline function _profile_allowed(out::C.NativeBasisState,
    input::C.NativeBasisState, leaf_ranks::NTuple{NF,Int},
    node_ranks::NTuple{5,Int}, active_mask::NTuple{NF,Bool})
    @inbounds for f in 1:NF
        if active_mask[f]
            _tensor_triangle_allowed(out.two_j[f], input.two_j[f],
                                     leaf_ranks[f]) || return false
        elseif out.two_j[f] != input.two_j[f]
            return false
        end
    end
    @inbounds for n in 1:4
        _tensor_triangle_allowed(out.couplings[n], input.couplings[n],
                                 node_ranks[n]) || return false
    end
    return node_ranks[5] == 0 # frozen L=0 -> L=0 scalar block
end

function _basis(N::Int, sector::AbstractString, ell::Int)
    4 <= N <= 9 || error("recoupled exact-L path supports 4 <= N <= 9")
    N == 5 && error("N=5 is outside the frozen O(5) comparison scope")
    sector == "00p" || error("recoupled exact-L path supports sector 00p")
    ell == 0 || error("recoupled exact-L path supports L=0")
    orb = J.orbit(N)
    towers = [J.multiplets(orb, n) for n in 0:N]
    states = C.NativeBasisState[]
    for occ in C._occupations_00p(N)
        lists = ntuple(f -> sort!(collect(keys(towers[occ[f] + 1]))), NF)
        for js0 in Iterators.product(lists...)
            js = ntuple(f -> Int(js0[f]), NF)
            for j12 in C._triangle_values(js[1], js[2]),
                j34 in C._triangle_values(js[3], js[4]),
                j1234 in C._triangle_values(j12, j34),
                j56 in C._triangle_values(js[5], js[6])
                0 in C._triangle_values(j1234, j56) || continue
                ar = ntuple(f -> 1:towers[occ[f] + 1][js[f]], NF)
                for a0 in Iterators.product(ar...)
                    push!(states, C.NativeBasisState(occ, js,
                        (j12, j34, j1234, j56),
                        ntuple(f -> Int(a0[f]), NF)))
                end
            end
        end
    end
    basis = C.NativeExactLBasis(N, String(sector), ell,
        "[[(J1,J2)J12,(J3,J4)J34]J1234,(J5,J6)J56]L",
        states, length(states))
    expected = EXPECTED_DIMENSIONS[N]
    basis.dim == expected || error("native basis dimension $(basis.dim) != $expected")
    return basis
end

# Projection is intentionally repeated at the public scope boundary so that
# N=7:9 retain all Gate-B fail-closed term coverage and fit checks.
function _coefficients(N::Int)
    raw = C._fuzzified_terms(N)
    density = C._decoded_terms(raw.density)
    gradient = C._decoded_terms(raw.gradient)
    field = C._decoded_terms(raw.field)
    coverage = C._channel_coverage(density, gradient, field)
    d1, rd, _ = C._onebody_projection(density, N, "density")
    g1, rg, _ = C._onebody_projection(gradient, N, "gradient")
    f1, rf, _ = C._onebody_projection(field, N, "field")
    dc = Dict{Tuple{Int,Int},Dict{Int,Float64}}()
    gc = Dict{Tuple{Int,Int},Dict{Int,Float64}}()
    residuals = Float64[rd, rg, rf]
    for f in 1:NF-1, g in f+1:NF
        x, r, _ = C._cross_projection(density, N, f, g, "density")
        dc[(f,g)] = x; push!(residuals, r)
    end
    for f in 1:5
        x, r, _ = C._cross_projection(gradient, N, f, 6, "gradient")
        gc[(f,6)] = x; push!(residuals, r)
    end
    tr = Dict{Tuple{Int,Int},Dict{Int,Float64}}()
    adjoint_residuals = Dict{Tuple{Int,Int},Float64}()
    for pair in ((1,2), (3,4))
        f, g = pair
        x, r, _ = C._transfer_distinct_projection(
            gradient, N, f, g, 6, :forward, "gradient")
        forward = C._transfer_distinct_target(gradient,N,f,g,6,:forward)
        reverse = C._transfer_distinct_target(gradient,N,f,g,6,:reverse)
        ar = maximum(abs, forward .- reverse)
        ar < C.PROJECTION_TOL || error("transfer adjoint gate failed for $pair: $ar")
        tr[pair] = x; adjoint_residuals[pair] = ar; push!(residuals, r)
    end
    x, r, _ = C._transfer_same_projection(gradient,N,5,6,:forward,"gradient")
    forward = C._transfer_same_target(gradient,N,5,6,:forward)
    reverse = C._transfer_same_target(gradient,N,5,6,:reverse)
    ar = maximum(abs, forward .- reverse)
    ar < C.PROJECTION_TOL || error("transfer adjoint gate failed for (5,5): $ar")
    tr[(5,5)] = x; adjoint_residuals[(5,5)] = ar; push!(residuals, r)
    expected_rank = 2(N - 2)
    all(sort!(collect(keys(v))) == [expected_rank] for v in values(tr)) ||
        error("unexpected transfer rank; expected doubled K=$expected_rank")
    worst = maximum(residuals)
    worst < C.PROJECTION_TOL ||
        error("coefficient projection residual $worst exceeds $(C.PROJECTION_TOL)")
    return (density_one=d1, gradient_one=g1, field_one=f1,
        density_cross=dc, gradient_cross=gc, transfer=tr,
        report=Dict{String,Any}(
            "passed" => true, "maximum_residual" => worst,
            "channel_coverage" => coverage,
            "transfer_two_K" => expected_rank,
            "transfer_adjoint_residuals" => adjoint_residuals,
            "method" => "balanced-tree recursive 9j over Gate-B projected JScheme RMEs"))
end

@inline function _spectator_signature(s::C.NativeBasisState,
    active::Tuple)
    return ntuple(f -> f in active ? (-1, -1) : (s.two_j[f], s.alpha[f]), NF)
end

function _cross_buckets(basis::C.NativeExactLBasis, pair::Tuple{Int,Int})
    buckets = Dict{Any,Vector{Int}}()
    for (i, s) in enumerate(basis.states)
        key = (s.occupation, _spectator_signature(s, pair))
        push!(get!(() -> Int[], buckets, key), i)
    end
    return buckets
end

function _transfer_index(basis::C.NativeExactLBasis, active::Tuple)
    index = Dict{Any,Vector{Int}}()
    for (i, s) in enumerate(basis.states)
        key = (s.occupation, _spectator_signature(s, active))
        push!(get!(() -> Int[], index, key), i)
    end
    return index
end

@inline function _rme_value(kind::Symbol, orb, input::C.NativeBasisState,
    out::C.NativeBasisState, f::Int, two_k::Int)
    matrix = if kind === :t
        J.rme_t(orb, input.occupation[f], two_k,
                out.two_j[f], input.two_j[f])
    elseif kind === :create1
        J.rme_create1(orb, input.occupation[f],
                      out.two_j[f], input.two_j[f])
    elseif kind === :pair
        J.rme_pair(orb, out.occupation[f], two_k,
                   out.two_j[f], input.two_j[f])
    elseif kind === :y
        J.rme_y(orb, input.occupation[f], two_k,
                out.two_j[f], input.two_j[f])
    else
        error("unknown RME kind $kind")
    end
    return C._rme_entry(matrix, out.alpha[f], input.alpha[f])
end

function _add_cross!(triplets::_Triplets, basis::C.NativeExactLBasis,
    orb, pair::Tuple{Int,Int}, coefficients; scale::Float64=1.0)
    f, g = pair
    buckets = _cross_buckets(basis, pair)
    profiles = Dict(k => _cross_rank_profile(pair, k) for k in keys(coefficients))
    candidates = 0
    accepted = 0
    for inds in values(buckets), ii in inds, oo in inds
        candidates += 1
        input, out = basis.states[ii], basis.states[oo]
        for (two_k, coefficient) in coefficients
            leaf, nodes, mask = profiles[two_k]
            _profile_allowed(out, input, leaf, nodes, mask) || continue
            vf = _rme_value(:t, orb, input, out, f, two_k)
            vf == 0.0 && continue
            vg = _rme_value(:t, orb, input, out, g, two_k)
            vg == 0.0 && continue
            normalized = recoupled_angular_factor(out, input, leaf, nodes, mask)
            angular = C._phase(two_k ÷ 2) * sqrt(two_k + 1.0) * normalized
            value = scale * coefficient * angular * vf * vg
            abs(value) < DROP_TOL && continue
            _push!(triplets, oo, ii, value)
            accepted += 1
        end
    end
    return candidates, accepted
end

function _add_transfer_distinct!(triplets::_Triplets,
    basis::C.NativeExactLBasis, orb, pair::Tuple{Int,Int}, coefficients;
    scale::Float64=1.0)
    f, g = pair
    active = (f, g, 6)
    index = _transfer_index(basis, active)
    profiles = Dict(k => _transfer_distinct_profile(pair, basis.N - 1, k)
                    for k in keys(coefficients))
    candidates = 0
    accepted = 0
    for ((occupation, signature), sources) in index
        occupation[6] >= 2 || continue
        destination = ntuple(x -> x == f || x == g ? occupation[x] + 1 :
                                  x == 6 ? occupation[x] - 2 : occupation[x], NF)
        destinations = get(index, (destination, signature), Int[])
        for ii in sources, oo in destinations
            candidates += 1
            input, out = basis.states[ii], basis.states[oo]
            for (two_K, coefficient) in coefficients
                leaf, nodes, mask = profiles[two_K]
                _profile_allowed(out, input, leaf, nodes, mask) || continue
                vf = _rme_value(:create1, orb, input, out, f, basis.N - 1)
                vf == 0.0 && continue
                vg = _rme_value(:create1, orb, input, out, g, basis.N - 1)
                vg == 0.0 && continue
                vh = _rme_value(:y, orb, input, out, 6, two_K)
                vh == 0.0 && continue
                normalized = recoupled_angular_factor(out, input, leaf, nodes, mask)
                angular = C._phase(two_K ÷ 2) * sqrt(two_K + 1.0) * normalized
                value = scale * coefficient * C._phase(occupation[f]) * angular * vf * vg * vh
                abs(value) < DROP_TOL && continue
                _push!(triplets, oo, ii, value)
                _push!(triplets, ii, oo, value)
                accepted += 2
            end
        end
    end
    return candidates, accepted
end

function _add_transfer_same!(triplets::_Triplets,
    basis::C.NativeExactLBasis, orb, coefficients; scale::Float64=1.0)
    active = (5, 6)
    index = _transfer_index(basis, active)
    profiles = Dict(k => _transfer_same_profile(k) for k in keys(coefficients))
    candidates = 0
    accepted = 0
    for ((occupation, signature), sources) in index
        occupation[6] >= 2 || continue
        destination = ntuple(x -> x == 5 ? occupation[x] + 2 :
                                  x == 6 ? occupation[x] - 2 : occupation[x], NF)
        destinations = get(index, (destination, signature), Int[])
        for ii in sources, oo in destinations
            candidates += 1
            input, out = basis.states[ii], basis.states[oo]
            for (two_K, coefficient) in coefficients
                leaf, nodes, mask = profiles[two_K]
                _profile_allowed(out, input, leaf, nodes, mask) || continue
                vf = _rme_value(:pair, orb, input, out, 5, two_K)
                vf == 0.0 && continue
                vh = _rme_value(:y, orb, input, out, 6, two_K)
                vh == 0.0 && continue
                normalized = recoupled_angular_factor(out, input, leaf, nodes, mask)
                angular = C._phase(two_K ÷ 2) * sqrt(two_K + 1.0) * normalized
                value = scale * coefficient * angular * vf * vh
                abs(value) < DROP_TOL && continue
                _push!(triplets, oo, ii, value)
                _push!(triplets, ii, oo, value)
                accepted += 2
            end
        end
    end
    return candidates, accepted
end

function _finalize(t::_Triplets, dim::Int, label::AbstractString;
    drop_tol::Float64=DROP_TOL)
    A = sparse(t.rows, t.cols, t.vals, dim, dim)
    droptol!(A, drop_tol)
    defect = norm(A - A') / max(norm(A), 1.0)
    defect < HERMITICITY_TOL ||
        error("recoupled $label assembly is not Hermitian: defect=$defect")
    A = sparse((A + A') / 2)
    droptol!(A, drop_tol)
    return A, defect
end

"""Assemble the complete native exact-L O(5) D/G/F/H matrices for N=4,6:9."""
function build_native_exact_l_recoupled(N::Integer;
    sector::AbstractString="00p", ell::Integer=0,
    drop_tol::Real=DROP_TOL, clear_caches::Bool=false,
    full_only::Bool=false)
    clear_caches && clear_recoupling_caches!()
    N = Int(N); ell = Int(ell)
    t0 = time_ns()
    basis = _basis(N, sector, ell)
    basis_seconds = (time_ns() - t0) / 1e9
    t0 = time_ns()
    coefficients = _coefficients(N)
    coefficient_seconds = (time_ns() - t0) / 1e9
    orb = J.orbit(N)

    t0 = time_ns()
    channel_stats = Dict{String,Any}()
    density = gradient = field = nothing
    dd = gd = fd = 0.0
    if full_only
        H = _Triplets()
        for (i, state) in enumerate(basis.states)
            diagonal = sum((C.DENSITY_COEFFICIENT * coefficients.density_one[f] +
                            C.GRADIENT_COEFFICIENT * coefficients.gradient_one[f] +
                            C.FIELD_COEFFICIENT * coefficients.field_one[f]) *
                           state.occupation[f] for f in 1:NF)
            _push!(H, i, i, diagonal)
        end
        for (pair, table) in sort!(collect(coefficients.density_cross); by=first)
            channel_stats["density_$(pair[1])$(pair[2])"] =
                _add_cross!(H, basis, orb, pair, table;
                            scale=C.DENSITY_COEFFICIENT)
        end
        for (pair, table) in sort!(collect(coefficients.gradient_cross); by=first)
            channel_stats["gradient_$(pair[1])$(pair[2])"] =
                _add_cross!(H, basis, orb, pair, table;
                            scale=C.GRADIENT_COEFFICIENT)
        end
        for pair in ((1,2), (3,4))
            channel_stats["transfer_$(pair[1])$(pair[2])"] =
                _add_transfer_distinct!(H, basis, orb, pair,
                    coefficients.transfer[pair]; scale=C.GRADIENT_COEFFICIENT)
        end
        channel_stats["transfer_55"] =
            _add_transfer_same!(H, basis, orb, coefficients.transfer[(5,5)];
                                scale=C.GRADIENT_COEFFICIENT)
        full, hd = _finalize(H, basis.dim, "full";
                             drop_tol=Float64(drop_tol))
        dd = gd = fd = hd
    else
        D, G, F = _Triplets(), _Triplets(), _Triplets()
        for (i, state) in enumerate(basis.states)
            _push!(D, i, i, sum(coefficients.density_one[f] * state.occupation[f]
                                for f in 1:NF))
            _push!(G, i, i, sum(coefficients.gradient_one[f] * state.occupation[f]
                                for f in 1:NF))
            _push!(F, i, i, sum(coefficients.field_one[f] * state.occupation[f]
                                for f in 1:NF))
        end
        for (pair, table) in sort!(collect(coefficients.density_cross); by=first)
            channel_stats["density_$(pair[1])$(pair[2])"] =
                _add_cross!(D, basis, orb, pair, table)
        end
        for (pair, table) in sort!(collect(coefficients.gradient_cross); by=first)
            channel_stats["gradient_$(pair[1])$(pair[2])"] =
                _add_cross!(G, basis, orb, pair, table)
        end
        for pair in ((1,2), (3,4))
            channel_stats["transfer_$(pair[1])$(pair[2])"] =
                _add_transfer_distinct!(G, basis, orb, pair,
                                        coefficients.transfer[pair])
        end
        channel_stats["transfer_55"] =
            _add_transfer_same!(G, basis, orb, coefficients.transfer[(5,5)])
        density, dd = _finalize(D, basis.dim, "density";
                                drop_tol=Float64(drop_tol))
        gradient, gd = _finalize(G, basis.dim, "gradient";
                                 drop_tol=Float64(drop_tol))
        field, fd = _finalize(F, basis.dim, "field";
                              drop_tol=Float64(drop_tol))
        full = sparse(C.DENSITY_COEFFICIENT .* density .+
                      C.GRADIENT_COEFFICIENT .* gradient .+
                      C.FIELD_COEFFICIENT .* field)
        droptol!(full, Float64(drop_tol))
    end
    operator_seconds = (time_ns() - t0) / 1e9

    report = copy(coefficients.report)
    report["schema_version"] = "o5-native-exact-l-recoupled-v1"
    report["native_exact_l_basis"] = true
    report["full_mscheme_constructed"] = false
    report["basis_dimension"] = basis.dim
    report["assembly_storage"] = "indexed-spectator-buckets+sparse-triplets"
    report["full_only"] = full_only
    report["angular_contraction"] = "recursive-balanced-tree-9j"
    report["assembly_hermiticity_defects"] = full_only ? Dict("full"=>dd) :
        Dict("density"=>dd, "gradient"=>gd, "field"=>fd)
    report["channel_candidate_and_accepted_counts"] = channel_stats
    report["cache_sizes"] = Dict("node_9j"=>length(_NODE_CACHE),
                                  "full_angular"=>length(_ANGULAR_CACHE))
    report["timings_seconds"] = Dict("basis"=>basis_seconds,
        "coefficient_projection"=>coefficient_seconds,
        "operator"=>operator_seconds,
        "total"=>basis_seconds + coefficient_seconds + operator_seconds)
    report["nnz"] = full_only ? Dict("full"=>nnz(full)) :
        Dict("density"=>nnz(density), "gradient"=>nnz(gradient),
             "field"=>nnz(field), "full"=>nnz(full))

    return (basis=basis, dimension=basis.dim, density=density,
        gradient=gradient, field=field, full=full,
        projected_coefficients=coefficients, projection=report,
        projection_report=report, timings=report["timings_seconds"])
end

end # module
