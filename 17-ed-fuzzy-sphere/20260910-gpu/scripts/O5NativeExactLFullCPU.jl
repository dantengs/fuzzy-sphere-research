module O5NativeExactLFullCPU

"""Native exact-L CPU matrices for the ordinary six-flavour O(5) model.

The basis is the balanced angular-momentum tree

    [[(J1 J2) J12, (J3 J4) J34] J1234, (J5 J6) J56] L .

Only single-flavour highest-weight spaces are ever represented.  Matrix
elements are assembled from their reduced matrix elements and explicit
Clebsch--Gordan contractions; no full M-scheme vector, change-of-basis matrix,
or M-scheme Hamiltonian is constructed by this module.

Every orbital coefficient used below is projected numerically from the
normal-ordered FuzzifiED terms.  The projection is accepted only when its
maximum coefficient-space residual is below `PROJECTION_TOL`.
"""

using FuzzifiED
using FuzzySphereLDiag
using LinearAlgebra
using SparseArrays

const J = FuzzySphereLDiag.JScheme
const NFLAVOURS = 6
const PROJECTION_TOL = 1.0e-10
const ASSEMBLY_TOL = 2.0e-10

const DENSITY_COEFFICIENT = 1.0
const GRADIENT_COEFFICIENT = -0.197
const FIELD_COEFFICIENT = -0.0985
const _PROJECTION_CACHE = Dict{Int,Any}()

export NativeBasisState, NativeExactLBasis,
       build_native_exact_l, build_native_exact_l_full_cpu,
       native_exact_l_term_matrices, project_fuzzified_coefficients,
       DENSITY_COEFFICIENT, GRADIENT_COEFFICIENT, FIELD_COEFFICIENT,
       PROJECTION_TOL

"""One coordinate of the balanced six-tower exact-L basis.

All angular momenta are doubled integers.  `couplings` is
`(2J12,2J34,2J1234,2J56)` and `alpha` labels the single-tower multiplicities.
"""
struct NativeBasisState
    occupation::NTuple{NFLAVOURS,Int}
    two_j::NTuple{NFLAVOURS,Int}
    couplings::NTuple{4,Int}
    alpha::NTuple{NFLAVOURS,Int}
end

"""The native exact-L coordinate list (not an M-scheme basis)."""
struct NativeExactLBasis
    N::Int
    sector::String
    ell::Int
    tree::String
    states::Vector{NativeBasisState}
    dim::Int
end

Base.length(basis::NativeExactLBasis) = basis.dim
Base.getindex(basis::NativeExactLBasis, i::Integer) = basis.states[i]

@inline _phase(n::Integer) = isodd(n) ? -1.0 : 1.0

function _check_scope(N::Integer, sector::AbstractString, ell::Integer)
    Int(N) in (4, 6) || error("the audited full native CPU implementation supports N=4 or N=6")
    sector == "00p" || error("the audited full native CPU implementation supports sector 00p only")
    Int(ell) == 0 || error("the audited full native CPU implementation supports L=0 only")
    return Int(N)
end

"""Occupation partitions satisfying the two Cartan charges and 00p parity."""
function _occupations_00p(N::Int)
    out = NTuple{NFLAVOURS,Int}[]
    for n1 in 0:N, n2 in 0:N-n1, n3 in 0:N-n1-n2,
        n4 in 0:N-n1-n2-n3, n5 in 0:N-n1-n2-n3-n4
        n6 = N - n1 - n2 - n3 - n4 - n5
        n1 == n2 || continue
        n3 == n4 || continue
        iseven(n1 + n2 + n3 + n4 + n5) || continue
        push!(out, (n1, n2, n3, n4, n5, n6))
    end
    return out
end

@inline function _triangle_values(a::Int, b::Int)
    return abs(a - b):2:(a + b)
end

"""Construct the balanced-tree native basis directly from paper tower multiplets."""
function _native_basis(N::Int; sector::AbstractString="00p", ell::Int=0)
    _check_scope(N, sector, ell)
    orb = J.orbit(N)
    multiplets = [J.multiplets(orb, n) for n in 0:N]
    states = NativeBasisState[]
    two_L = 2ell

    for occupation in _occupations_00p(N)
        js_lists = ntuple(f -> sort!(collect(keys(multiplets[occupation[f] + 1]))),
                            NFLAVOURS)
        for js0 in Iterators.product(js_lists...)
            js = ntuple(f -> Int(js0[f]), NFLAVOURS)
            for j12 in _triangle_values(js[1], js[2]),
                j34 in _triangle_values(js[3], js[4]),
                j1234 in _triangle_values(j12, j34),
                j56 in _triangle_values(js[5], js[6])
                two_L in _triangle_values(j1234, j56) || continue
                coupling = (j12, j34, j1234, j56)
                alpha_ranges = ntuple(f -> 1:multiplets[occupation[f] + 1][js[f]],
                                      NFLAVOURS)
                for alpha0 in Iterators.product(alpha_ranges...)
                    alpha = ntuple(f -> Int(alpha0[f]), NFLAVOURS)
                    push!(states, NativeBasisState(occupation, js, coupling, alpha))
                end
            end
        end
    end
    return NativeExactLBasis(N, String(sector), ell,
        "[[(J1,J2)J12,(J3,J4)J34]J1234,(J5,J6)J56]L",
        states, length(states))
end

# ---------------------------------------------------------------------------
# FuzzifiED term extraction and residual-asserted coefficient projections
# ---------------------------------------------------------------------------

function _matrix_unit(n::Int, i::Int, j::Int)
    result = zeros(Float64, n, n)
    result[i, j] = 1.0
    return result
end

function _fuzzified_terms(N::Int)
    FuzzifiED.ElementType = Float64
    FuzzifiED.ObsNormRadSq = N
    nf = NFLAVOURS
    matu = Matrix{ComplexF64}(I, nf, nf)
    for i in (1, 3)
        matu[i:i+1, i:i+1] =
            [1 / sqrt(2) 1 / sqrt(2); im / sqrt(2) -im / sqrt(2)]
    end
    mat0 = _matrix_unit(nf, nf, nf)
    matv = [matu' * (_matrix_unit(nf, i, nf) + _matrix_unit(nf, nf, i)) * matu
            for i in 1:5]
    density = SimplifyTerms(GetIntegral(GetDensityObs(N, nf)' *
                                        GetDensityObs(N, nf)))
    gradient = SimplifyTerms(GetIntegral(GetDensityObs.(N, nf, matv)' *
                                         Laplacian.(GetDensityObs.(N, nf, matv))))
    field = SimplifyTerms(GetPolTerms(N, nf, mat0))
    return (; density, gradient, field)
end

@inline _flavour(orbital::Integer) = mod(Int(orbital) - 1, NFLAVOURS) + 1
@inline _orbital(orbital::Integer) = div(Int(orbital) - 1, NFLAVOURS)

"""Decode a FuzzifiED term into flavor-ordered local strings.

The inversion sign is the CAR sign required to group the global fermion
string into flavor blocks.  Odd local strings receive their occupation
dependent Jordan--Wigner signs later, at matrix-assembly time.
"""
function _decode_term(term)
    raw = [(term.cstr[i] == 1, _flavour(term.cstr[i + 1]),
            _orbital(term.cstr[i + 1])) for i in 1:2:length(term.cstr)]
    inversions = 0
    for i in 1:length(raw)-1, k in i+1:length(raw)
        inversions += raw[i][2] > raw[k][2]
    end
    groups = ntuple(_ -> Tuple{Bool,Int}[], NFLAVOURS)
    for (dagger, flavour, orbital) in raw
        push!(groups[flavour], (dagger, orbital))
    end
    c = ComplexF64(term.coeff) * _phase(inversions)
    abs(imag(c)) <= 1.0e-12 * max(1.0, abs(c)) ||
        error("normal-ordered O(5) term has an unexpected complex coefficient: $c")
    return (coefficient=real(c), groups=groups)
end

function _decoded_terms(terms)
    return [_decode_term(term) for term in terms]
end

@inline _nonempty_flavours(decoded) =
    Tuple(f for f in 1:NFLAVOURS if !isempty(decoded.groups[f]))

function _onebody_projection(decoded, N::Int, label::AbstractString)
    coefficients = zeros(NFLAVOURS)
    residual = 0.0
    per_flavour = Dict{Int,Float64}()
    for f in 1:NFLAVOURS
        target = zeros(N, N)
        for term in decoded
            _nonempty_flavours(term) == (f,) || continue
            ops = term.groups[f]
            length(ops) == 2 || continue
            ops[1][1] && !ops[2][1] || continue
            target[ops[1][2] + 1, ops[2][2] + 1] += term.coefficient
        end
        c = tr(target) / N
        r = maximum(abs, target - c * I)
        residual = max(residual, r)
        coefficients[f] = c
        per_flavour[f] = r
    end
    residual < PROJECTION_TOL ||
        error("$label one-body scalar projection failed: residual=$residual")
    return coefficients, residual, per_flavour
end

function _cross_target(decoded, N::Int, f::Int, g::Int)
    target = zeros(N, N, N, N)
    for term in decoded
        _nonempty_flavours(term) == (f, g) || continue
        of, og = term.groups[f], term.groups[g]
        (length(of) == 2 && length(og) == 2) || continue
        (of[1][1] && !of[2][1] && og[1][1] && !og[2][1]) || continue
        target[of[1][2] + 1, of[2][2] + 1,
               og[1][2] + 1, og[2][2] + 1] += term.coefficient
    end
    return target
end

function _cross_basis(N::Int, two_k::Int)
    basis = zeros(N, N, N, N)
    for two_q in -two_k:2:two_k
        tf = J.t_coefficient_matrix(N, two_k, two_q)
        tg = J.t_coefficient_matrix(N, two_k, -two_q)
        p = _phase(two_q ÷ 2)
        @inbounds for l2 in 1:N, l1 in 1:N, k2 in 1:N, k1 in 1:N
            basis[k1, l1, k2, l2] += p * tf[k1, l1] * tg[k2, l2]
        end
    end
    return basis
end

function _fit_tensor_basis(target::AbstractArray, labelled_basis, label::AbstractString)
    kept = [(key, value) for (key, value) in labelled_basis
            if sum(abs2, value) > 1.0e-24]
    isempty(kept) && error("$label has no nonzero projection basis")
    design = hcat((vec(value) for (_, value) in kept)...)
    rhs = vec(target)
    fit = design \ rhs
    reconstructed = design * fit
    residual = maximum(abs, rhs .- reconstructed)
    relative = norm(rhs .- reconstructed) / max(norm(rhs), 1.0)
    residual < PROJECTION_TOL ||
        error("$label coefficient projection failed: residual=$residual")
    coefficients = Dict{Int,Float64}()
    for (i, (key, _)) in enumerate(kept)
        abs(fit[i]) > 1.0e-13 && (coefficients[Int(key)] = Float64(fit[i]))
    end
    return coefficients, residual, relative
end

function _cross_projection(decoded, N::Int, f::Int, g::Int, label::AbstractString)
    target = _cross_target(decoded, N, f, g)
    basis = [(two_k, _cross_basis(N, two_k)) for two_k in 0:2:2(N - 1)]
    return _fit_tensor_basis(target, basis, "$label flavours $f,$g")
end

function _pair_slots(N::Int)
    slots = Tuple{Int,Int}[]
    for a in 0:N-1, b in a+1:N-1
        push!(slots, (a, b))
    end
    return slots, Dict(pair => i for (i, pair) in enumerate(slots))
end

@inline function _canonical_pair(a::Int, b::Int, index)
    a == b && return (0, 0)
    a < b ? (index[(a, b)], 1) : (index[(b, a)], -1)
end

function _pair_vector(N::Int, terms, index)
    result = zeros(length(index))
    for (value, ops) in terms
        length(ops) == 2 || error("pair tensor contains a non-pair string")
        slot, sign = _canonical_pair(ops[1][2], ops[2][2], index)
        slot == 0 || (result[slot] += sign * value)
    end
    return result
end

function _transfer_distinct_target(decoded, N::Int, f::Int, g::Int, h::Int,
    direction::Symbol)
    _, pair_index = _pair_slots(N)
    target = zeros(N * N, length(pair_index))
    for term in decoded
        _nonempty_flavours(term) == (f, g, h) || continue
        of, og, oh = term.groups[f], term.groups[g], term.groups[h]
        (length(of) == 1 && length(og) == 1 && length(oh) == 2) || continue
        if direction == :forward
            (of[1][1] && og[1][1] && all(!op[1] for op in oh)) || continue
            slot, sign = _canonical_pair(oh[1][2], oh[2][2], pair_index)
            slot == 0 && continue
            row = of[1][2] * N + og[1][2] + 1
        else
            (!of[1][1] && !og[1][1] && all(op[1] for op in oh)) || continue
            slot, sign = _canonical_pair(oh[1][2], oh[2][2], pair_index)
            slot == 0 && continue
            row = of[1][2] * N + og[1][2] + 1
        end
        target[row, slot] += sign * term.coefficient
    end
    return target
end

function _transfer_distinct_basis(N::Int, two_K::Int, direction::Symbol)
    _, pair_index = _pair_slots(N)
    result = zeros(N * N, length(pair_index))
    two_j = N - 1
    for two_M in -two_K:2:two_K
        pair_terms = direction == :forward ?
            J.pair_y_terms(N, two_K, -two_M) :
            J.pair_create_terms(N, two_K, two_M)
        pair = _pair_vector(N, pair_terms, pair_index)
        p = _phase(two_M ÷ 2)
        for k1 in 0:N-1, k2 in 0:N-1
            m1, m2 = 2k1 - two_j, 2k2 - two_j
            m1 + m2 == two_M || continue
            c = J.cg(two_j, m1, two_j, m2, two_K, two_M)
            c == 0.0 && continue
            row = k1 * N + k2 + 1
            @inbounds result[row, :] .+= (p * c) .* pair
        end
    end
    return result
end

function _transfer_distinct_projection(decoded, N::Int, f::Int, g::Int, h::Int,
    direction::Symbol, label::AbstractString)
    target = _transfer_distinct_target(decoded, N, f, g, h, direction)
    basis = [(two_K, _transfer_distinct_basis(N, two_K, direction))
             for two_K in 0:2:2(N - 1)]
    return _fit_tensor_basis(target, basis,
        "$label transfer $direction flavours $f,$g,$h")
end

function _transfer_same_target(decoded, N::Int, f::Int, h::Int,
    direction::Symbol)
    _, pair_index = _pair_slots(N)
    target = zeros(length(pair_index), length(pair_index))
    for term in decoded
        _nonempty_flavours(term) == (f, h) || continue
        of, oh = term.groups[f], term.groups[h]
        (length(of) == 2 && length(oh) == 2) || continue
        if direction == :forward
            (all(op[1] for op in of) && all(!op[1] for op in oh)) || continue
        else
            (all(!op[1] for op in of) && all(op[1] for op in oh)) || continue
        end
        sf, signf = _canonical_pair(of[1][2], of[2][2], pair_index)
        sh, signh = _canonical_pair(oh[1][2], oh[2][2], pair_index)
        (sf == 0 || sh == 0) && continue
        target[sf, sh] += signf * signh * term.coefficient
    end
    return target
end

function _transfer_same_basis(N::Int, two_K::Int, direction::Symbol)
    _, pair_index = _pair_slots(N)
    result = zeros(length(pair_index), length(pair_index))
    for two_M in -two_K:2:two_K
        left_terms = direction == :forward ?
            J.pair_create_terms(N, two_K, two_M) :
            J.pair_y_terms(N, two_K, two_M)
        right_terms = direction == :forward ?
            J.pair_y_terms(N, two_K, -two_M) :
            J.pair_create_terms(N, two_K, -two_M)
        left = _pair_vector(N, left_terms, pair_index)
        right = _pair_vector(N, right_terms, pair_index)
        result .+= _phase(two_M ÷ 2) .* (left * right')
    end
    return result
end

function _transfer_same_projection(decoded, N::Int, f::Int, h::Int,
    direction::Symbol, label::AbstractString)
    target = _transfer_same_target(decoded, N, f, h, direction)
    basis = [(two_K, _transfer_same_basis(N, two_K, direction))
             for two_K in 0:2:2(N - 1)]
    return _fit_tensor_basis(target, basis,
        "$label transfer $direction flavours $f,$h")
end

function _term_count(predicate, decoded)
    return count(predicate, decoded)
end

@inline function _is_onebody(term)
    nonempty = _nonempty_flavours(term)
    length(nonempty) == 1 || return false
    ops = term.groups[only(nonempty)]
    return length(ops) == 2 && ops[1][1] && !ops[2][1]
end

@inline function _is_number_conserving_cross(term, allowed_pairs)
    nonempty = _nonempty_flavours(term)
    length(nonempty) == 2 || return false
    nonempty in allowed_pairs || return false
    return all(begin
        ops = term.groups[f]
        length(ops) == 2 && ops[1][1] && !ops[2][1]
    end for f in nonempty)
end

function _transfer_channel(term)
    nonempty = _nonempty_flavours(term)
    for (f, g) in ((1, 2), (3, 4))
        nonempty == (f, g, 6) || continue
        of, og, o6 = term.groups[f], term.groups[g], term.groups[6]
        (length(of) == 1 && length(og) == 1 && length(o6) == 2) ||
            return nothing
        if of[1][1] && og[1][1] && all(!op[1] for op in o6)
            return Symbol("transfer_$(f)$(g)_forward")
        elseif !of[1][1] && !og[1][1] && all(op[1] for op in o6)
            return Symbol("transfer_$(f)$(g)_reverse")
        end
        return nothing
    end
    if nonempty == (5, 6)
        o5, o6 = term.groups[5], term.groups[6]
        (length(o5) == 2 && length(o6) == 2) || return nothing
        if all(op[1] for op in o5) && all(!op[1] for op in o6)
            return :transfer_55_forward
        elseif all(!op[1] for op in o5) && all(op[1] for op in o6)
            return :transfer_55_reverse
        end
    end
    return nothing
end

"""Fail-closed classification of every normal-ordered source term."""
function _channel_coverage(density_terms, gradient_terms, field_terms)
    density_counts = Dict{Symbol,Int}(:onebody => 0, :cross => 0,
                                      :same_flavour_quartic => 0)
    density_pairs = Tuple((f, g) for f in 1:NFLAVOURS-1 for g in f+1:NFLAVOURS)
    for term in density_terms
        if _is_onebody(term)
            density_counts[:onebody] += 1
        elseif _is_number_conserving_cross(term, density_pairs)
            density_counts[:cross] += 1
        else
            nonempty = _nonempty_flavours(term)
            if length(nonempty) == 1 && length(term.groups[only(nonempty)]) == 4
                density_counts[:same_flavour_quartic] += 1
            else
                error("density term lies outside the native channel manifest: flavours=$nonempty")
            end
        end
    end

    gradient_counts = Dict{Symbol,Int}(
        :onebody => 0, :cross_a6 => 0,
        :transfer_12_forward => 0, :transfer_12_reverse => 0,
        :transfer_34_forward => 0, :transfer_34_reverse => 0,
        :transfer_55_forward => 0, :transfer_55_reverse => 0,
        :same_flavour_quartic => 0)
    gradient_pairs = Tuple((f, 6) for f in 1:5)
    for term in gradient_terms
        if _is_onebody(term)
            gradient_counts[:onebody] += 1
        elseif _is_number_conserving_cross(term, gradient_pairs)
            gradient_counts[:cross_a6] += 1
        else
            transfer = _transfer_channel(term)
            if transfer !== nothing
                gradient_counts[transfer] += 1
            else
                nonempty = _nonempty_flavours(term)
                if length(nonempty) == 1 && length(term.groups[only(nonempty)]) == 4
                    gradient_counts[:same_flavour_quartic] += 1
                else
                    error("gradient term lies outside the native channel manifest: flavours=$nonempty")
                end
            end
        end
    end

    field_counts = Dict{Symbol,Int}(:onebody_f6 => 0)
    for term in field_terms
        _is_onebody(term) ||
            error("field term lies outside the native one-body channel manifest")
        _nonempty_flavours(term) == (6,) ||
            error("field term acts outside flavour 6")
        field_counts[:onebody_f6] += 1
    end

    sum(values(density_counts)) == length(density_terms) ||
        error("density channel coverage count is incomplete")
    sum(values(gradient_counts)) == length(gradient_terms) ||
        error("gradient channel coverage count is incomplete")
    sum(values(field_counts)) == length(field_terms) ||
        error("field channel coverage count is incomplete")
    density_counts[:same_flavour_quartic] == 0 ||
        error("density contains unexpected same-flavour quartic terms")
    gradient_counts[:same_flavour_quartic] == 0 ||
        error("gradient contains unexpected same-flavour quartic terms")
    return Dict{String,Any}(
        "passed" => true,
        "density" => density_counts,
        "gradient" => gradient_counts,
        "field" => field_counts,
        "density_terms_classified" => sum(values(density_counts)),
        "gradient_terms_classified" => sum(values(gradient_counts)),
        "field_terms_classified" => sum(values(field_counts)))
end

"""Project all native channel weights from FuzzifiED normal-ordered terms.

The returned named tuple contains both machine-usable coefficient tables and
an audit report.  No many-body basis is constructed during this projection.
"""
function project_fuzzified_coefficients(N::Integer; sector::AbstractString="00p",
    ell::Integer=0)
    N = _check_scope(N, sector, ell)
    haskey(_PROJECTION_CACHE, N) && return _PROJECTION_CACHE[N]
    raw = _fuzzified_terms(N)
    density_terms = _decoded_terms(raw.density)
    gradient_terms = _decoded_terms(raw.gradient)
    field_terms = _decoded_terms(raw.field)
    coverage = _channel_coverage(density_terms, gradient_terms, field_terms)

    density_one, rd1, rd1f = _onebody_projection(density_terms, N, "density")
    gradient_one, rg1, rg1f = _onebody_projection(gradient_terms, N, "gradient")
    field_one, rf1, rf1f = _onebody_projection(field_terms, N, "field")

    density_cross = Dict{Tuple{Int,Int},Dict{Int,Float64}}()
    density_cross_residual = Dict{Tuple{Int,Int},Float64}()
    density_cross_relative = Dict{Tuple{Int,Int},Float64}()
    for f in 1:NFLAVOURS-1, g in f+1:NFLAVOURS
        c, r, rr = _cross_projection(density_terms, N, f, g, "density")
        density_cross[(f, g)] = c
        density_cross_residual[(f, g)] = r
        density_cross_relative[(f, g)] = rr
    end

    gradient_cross = Dict{Tuple{Int,Int},Dict{Int,Float64}}()
    gradient_cross_residual = Dict{Tuple{Int,Int},Float64}()
    gradient_cross_relative = Dict{Tuple{Int,Int},Float64}()
    for f in 1:5
        c, r, rr = _cross_projection(gradient_terms, N, f, 6, "gradient")
        gradient_cross[(f, 6)] = c
        gradient_cross_residual[(f, 6)] = r
        gradient_cross_relative[(f, 6)] = rr
    end

    transfer = Dict{Tuple{Int,Int},Dict{Int,Float64}}()
    transfer_residual = Dict{Tuple{Int,Int,Symbol},Float64}()
    transfer_relative = Dict{Tuple{Int,Int,Symbol},Float64}()
    transfer_adjoint_residual = Dict{Tuple{Int,Int},Float64}()
    for (f, g) in ((1, 2), (3, 4))
        cf, rf, rrf = _transfer_distinct_projection(
            gradient_terms, N, f, g, 6, :forward, "gradient")
        forward_target = _transfer_distinct_target(
            gradient_terms, N, f, g, 6, :forward)
        reverse_target = _transfer_distinct_target(
            gradient_terms, N, f, g, 6, :reverse)
        adjoint_residual = maximum(abs, forward_target .- reverse_target)
        adjoint_relative = norm(forward_target .- reverse_target) /
                           max(norm(forward_target), norm(reverse_target), 1.0)
        adjoint_residual < PROJECTION_TOL ||
            error("gradient reverse transfer source is not the forward adjoint for $f,$g: residual=$adjoint_residual")
        transfer[(f, g)] = cf
        transfer_residual[(f, g, :forward)] = rf
        transfer_residual[(f, g, :reverse_adjoint)] = adjoint_residual
        transfer_relative[(f, g, :forward)] = rrf
        transfer_relative[(f, g, :reverse_adjoint)] = adjoint_relative
        transfer_adjoint_residual[(f, g)] = adjoint_residual
    end
    cf, rf, rrf = _transfer_same_projection(
        gradient_terms, N, 5, 6, :forward, "gradient")
    forward_target = _transfer_same_target(gradient_terms, N, 5, 6, :forward)
    reverse_target = _transfer_same_target(gradient_terms, N, 5, 6, :reverse)
    adjoint_residual = maximum(abs, forward_target .- reverse_target)
    adjoint_relative = norm(forward_target .- reverse_target) /
                       max(norm(forward_target), norm(reverse_target), 1.0)
    adjoint_residual < PROJECTION_TOL ||
        error("gradient reverse transfer source is not the forward adjoint for 5,5: residual=$adjoint_residual")
    transfer[(5, 5)] = cf
    transfer_residual[(5, 5, :forward)] = rf
    transfer_residual[(5, 5, :reverse_adjoint)] = adjoint_residual
    transfer_relative[(5, 5, :forward)] = rrf
    transfer_relative[(5, 5, :reverse_adjoint)] = adjoint_relative
    transfer_adjoint_residual[(5, 5)] = adjoint_residual

    expected_rank = 2(N - 2)
    for (pair, coefficients) in transfer
        collect(keys(coefficients)) == [expected_rank] ||
            error("gradient transfer $pair has ranks $(sort!(collect(keys(coefficients)))) instead of $expected_rank")
    end

    # A same-flavour quartic channel would require pair_scalar.  Its absence
    # after normal ordering is checked explicitly instead of assumed.
    density_same_count = _term_count(density_terms) do term
        nonempty = _nonempty_flavours(term)
        length(nonempty) == 1 && length(term.groups[only(nonempty)]) == 4
    end
    gradient_same_count = _term_count(gradient_terms) do term
        nonempty = _nonempty_flavours(term)
        length(nonempty) == 1 && length(term.groups[only(nonempty)]) == 4
    end
    density_same_count == 0 || error("density contains unexpected same-flavour quartic terms")
    gradient_same_count == 0 || error("gradient contains unexpected same-flavour quartic terms")

    residuals = Float64[rd1, rg1, rf1]
    append!(residuals, values(density_cross_residual))
    append!(residuals, values(gradient_cross_residual))
    append!(residuals, values(transfer_residual))
    max_residual = maximum(residuals)
    max_residual < PROJECTION_TOL ||
        error("O(5) native coefficient projection exceeds tolerance: $max_residual")

    report = Dict{String,Any}(
        "method" => "numerical projection of FuzzifiED normal-ordered Terms onto paper JScheme tensor primitives",
        "tolerance" => PROJECTION_TOL,
        "maximum_residual" => max_residual,
        "projection_residual" => max_residual,
        "passed" => true,
        "density_onebody_residual" => rd1,
        "gradient_onebody_residual" => rg1,
        "field_onebody_residual" => rf1,
        "density_onebody_by_flavour" => density_one,
        "gradient_onebody_by_flavour" => gradient_one,
        "field_onebody_by_flavour" => field_one,
        "density_cross_residuals" => density_cross_residual,
        "gradient_cross_residuals" => gradient_cross_residual,
        "transfer_residuals" => transfer_residual,
        "transfer_adjoint_residuals" => transfer_adjoint_residual,
        "density_cross_relative_residuals" => density_cross_relative,
        "gradient_cross_relative_residuals" => gradient_cross_relative,
        "transfer_relative_residuals" => transfer_relative,
        "same_flavour_pair_scalar" => Dict(
            "density_term_count" => density_same_count,
            "gradient_term_count" => gradient_same_count,
            "coefficient" => 0.0,
            "residual" => 0.0),
        "transfer_two_K" => expected_rank,
        "normal_ordered_term_counts" => Dict(
            "density" => length(density_terms),
            "gradient" => length(gradient_terms),
            "field" => length(field_terms)),
        "channel_coverage" => coverage,
        "onebody_per_flavour_residuals" => Dict(
            "density" => rd1f, "gradient" => rg1f, "field" => rf1f),
    )
    result = (density_one=density_one, gradient_one=gradient_one,
        field_one=field_one, density_cross=density_cross,
        gradient_cross=gradient_cross, transfer=transfer, report=report)
    _PROJECTION_CACHE[N] = result
    return result
end

# ---------------------------------------------------------------------------
# Explicit balanced-tree Clebsch--Gordan contraction
# ---------------------------------------------------------------------------

function _pair_expansion(ja::Int, jb::Int, jab::Int)
    result = Tuple{Int,Int,Int,Float64}[]
    for ma in -ja:2:ja, mb in -jb:2:jb
        M = ma + mb
        abs(M) <= jab || continue
        c = J.cg(ja, ma, jb, mb, jab, M)
        c == 0.0 || push!(result, (ma, mb, M, c))
    end
    return result
end

"""Magnetic expansion of one native angular path, used only transiently."""
function _coupled_amplitudes(state::NativeBasisState, two_L::Int)
    js = state.two_j
    j12, j34, j1234, j56 = state.couplings
    p12 = _pair_expansion(js[1], js[2], j12)
    p34 = _pair_expansion(js[3], js[4], j34)
    p56 = _pair_expansion(js[5], js[6], j56)
    result = Dict{NTuple{NFLAVOURS,Int},Float64}()
    M = two_L # stretched total component; for the supported L=0 this is zero
    for (m1, m2, M12, c12) in p12, (m3, m4, M34, c34) in p34
        M1234 = M12 + M34
        abs(M1234) <= j1234 || continue
        c1234 = J.cg(j12, M12, j34, M34, j1234, M1234)
        c1234 == 0.0 && continue
        for (m5, m6, M56, c56) in p56
            M1234 + M56 == M || continue
            cL = J.cg(j1234, M1234, j56, M56, two_L, M)
            cL == 0.0 && continue
            result[(m1, m2, m3, m4, m5, m6)] = c12 * c34 * c1234 * c56 * cL
        end
    end
    defect = abs(sum(abs2, values(result)) - 1.0)
    defect < 5.0e-12 || error("balanced-tree CG path is not normalized: defect=$defect")
    return result
end

function _components_cross(f::Int, g::Int, two_k::Int)
    result = Tuple{NTuple{NFLAVOURS,Int},Float64}[]
    for q in -two_k:2:two_k
        qs = ntuple(h -> h == f ? q : h == g ? -q : 0, NFLAVOURS)
        push!(result, (qs, _phase(q ÷ 2)))
    end
    return result
end

function _components_transfer_distinct(f::Int, g::Int, h::Int, N::Int,
    two_K::Int)
    two_j = N - 1
    result = Tuple{NTuple{NFLAVOURS,Int},Float64}[]
    for qf in -two_j:2:two_j, qg in -two_j:2:two_j
        M = qf + qg
        abs(M) <= two_K || continue
        c = J.cg(two_j, qf, two_j, qg, two_K, M)
        c == 0.0 && continue
        qs = ntuple(x -> x == f ? qf : x == g ? qg : x == h ? -M : 0,
                    NFLAVOURS)
        push!(result, (qs, _phase(M ÷ 2) * c))
    end
    return result
end

function _components_transfer_same(f::Int, h::Int, two_K::Int)
    result = Tuple{NTuple{NFLAVOURS,Int},Float64}[]
    for M in -two_K:2:two_K
        qs = ntuple(x -> x == f ? M : x == h ? -M : 0, NFLAVOURS)
        push!(result, (qs, _phase(M ÷ 2)))
    end
    return result
end

function _spectators_match(out::NativeBasisState, input::NativeBasisState,
    active::NTuple{K,Int}) where {K}
    for f in 1:NFLAVOURS
        f in active && continue
        out.occupation[f] == input.occupation[f] || return false
        out.two_j[f] == input.two_j[f] || return false
        out.alpha[f] == input.alpha[f] || return false
    end
    return true
end

"""Angular coefficient after factoring out every active leaf RME.

`components` contains the unnormalised scalar-dot component weights.  Thus a
two-tensor dot uses `(-1)^q`; equivalently it is the normalized rank-zero
coupling multiplied by `sqrt(2k+1)`.
"""
function _angular_factor(out::NativeBasisState, input::NativeBasisState,
    active::NTuple{K,Int}, ranks::NTuple{K,Int}, components,
    amp_out, amp_in) where {K}
    total = 0.0
    for (ms, ket_amp) in amp_in, (qs, weight) in components
        mout = ntuple(f -> ms[f] + qs[f], NFLAVOURS)
        bra_amp = get(amp_out, mout, 0.0)
        bra_amp == 0.0 && continue
        leaf = 1.0
        for a in 1:K
            f, rank = active[a], ranks[a]
            c = J.cg(input.two_j[f], ms[f], rank, qs[f],
                     out.two_j[f], mout[f])
            c == 0.0 && (leaf = 0.0; break)
            leaf *= c / sqrt(out.two_j[f] + 1.0)
        end
        total += bra_amp * ket_amp * weight * leaf
    end
    return total
end

@inline function _rme_entry(matrix, ao::Int, ai::Int)
    matrix === nothing && return 0.0
    return matrix[ao, ai]
end

function _add_cross!(matrix::Matrix{Float64}, basis::NativeExactLBasis,
    groups, amplitudes, orb, pair::Tuple{Int,Int}, coefficients)
    f, g = pair
    active = (f, g)
    component_tables = Dict(two_k => _components_cross(f, g, two_k)
                            for two_k in keys(coefficients))
    for indices in values(groups), ii in indices, oo in indices
        input, out = basis.states[ii], basis.states[oo]
        _spectators_match(out, input, active) || continue
        for (two_k, coefficient) in coefficients
            abs(out.two_j[f] - input.two_j[f]) <= two_k <=
                out.two_j[f] + input.two_j[f] || continue
            abs(out.two_j[g] - input.two_j[g]) <= two_k <=
                out.two_j[g] + input.two_j[g] || continue
            rf = J.rme_t(orb, input.occupation[f], two_k,
                         out.two_j[f], input.two_j[f])
            rg = J.rme_t(orb, input.occupation[g], two_k,
                         out.two_j[g], input.two_j[g])
            vf = _rme_entry(rf, out.alpha[f], input.alpha[f])
            vg = _rme_entry(rg, out.alpha[g], input.alpha[g])
            (vf == 0.0 || vg == 0.0) && continue
            angular = _angular_factor(out, input, active, (two_k, two_k),
                component_tables[two_k], amplitudes[oo], amplitudes[ii])
            matrix[oo, ii] += coefficient * angular * vf * vg
        end
    end
    return matrix
end

function _add_transfer_distinct!(matrix::Matrix{Float64},
    basis::NativeExactLBasis, groups, amplitudes, orb, pair::Tuple{Int,Int},
    coefficients)
    f, g = pair
    active = (f, g, 6)
    component_tables = Dict(two_K =>
        _components_transfer_distinct(f, g, 6, basis.N, two_K)
        for two_K in keys(coefficients))
    for (occupation, sources) in groups
        occupation[6] >= 2 || continue
        destination = ntuple(x -> x == f || x == g ? occupation[x] + 1 :
                                  x == 6 ? occupation[x] - 2 : occupation[x],
                             NFLAVOURS)
        destinations = get(groups, destination, Int[])
        isempty(destinations) && continue
        jw = _phase(occupation[f])
        for ii in sources, oo in destinations
            input, out = basis.states[ii], basis.states[oo]
            _spectators_match(out, input, active) || continue
            for (two_K, coefficient) in coefficients
                r1 = J.rme_create1(orb, input.occupation[f],
                                   out.two_j[f], input.two_j[f])
                r2 = J.rme_create1(orb, input.occupation[g],
                                   out.two_j[g], input.two_j[g])
                r6 = J.rme_y(orb, input.occupation[6], two_K,
                             out.two_j[6], input.two_j[6])
                v1 = _rme_entry(r1, out.alpha[f], input.alpha[f])
                v2 = _rme_entry(r2, out.alpha[g], input.alpha[g])
                v6 = _rme_entry(r6, out.alpha[6], input.alpha[6])
                (v1 == 0.0 || v2 == 0.0 || v6 == 0.0) && continue
                angular = _angular_factor(out, input, active,
                    (basis.N - 1, basis.N - 1, two_K),
                    component_tables[two_K],
                    amplitudes[oo], amplitudes[ii])
                value = coefficient * jw * angular * v1 * v2 * v6
                matrix[oo, ii] += value
                matrix[ii, oo] += value
            end
        end
    end
    return matrix
end

function _add_transfer_same!(matrix::Matrix{Float64},
    basis::NativeExactLBasis, groups, amplitudes, orb, coefficients)
    active = (5, 6)
    component_tables = Dict(two_K => _components_transfer_same(5, 6, two_K)
                            for two_K in keys(coefficients))
    for (occupation, sources) in groups
        occupation[6] >= 2 || continue
        destination = ntuple(x -> x == 5 ? occupation[x] + 2 :
                                  x == 6 ? occupation[x] - 2 : occupation[x],
                             NFLAVOURS)
        destinations = get(groups, destination, Int[])
        isempty(destinations) && continue
        for ii in sources, oo in destinations
            input, out = basis.states[ii], basis.states[oo]
            _spectators_match(out, input, active) || continue
            for (two_K, coefficient) in coefficients
                r5 = J.rme_pair(orb, out.occupation[5], two_K,
                                out.two_j[5], input.two_j[5])
                r6 = J.rme_y(orb, input.occupation[6], two_K,
                             out.two_j[6], input.two_j[6])
                v5 = _rme_entry(r5, out.alpha[5], input.alpha[5])
                v6 = _rme_entry(r6, out.alpha[6], input.alpha[6])
                (v5 == 0.0 || v6 == 0.0) && continue
                angular = _angular_factor(out, input, active, (two_K, two_K),
                    component_tables[two_K],
                    amplitudes[oo], amplitudes[ii])
                value = coefficient * angular * v5 * v6
                matrix[oo, ii] += value
                matrix[ii, oo] += value
            end
        end
    end
    return matrix
end

function _sparsify_symmetric(matrix::Matrix{Float64}, label::AbstractString;
    drop_tol::Float64=1.0e-14)
    defect = norm(matrix - matrix') / max(norm(matrix), 1.0)
    defect < ASSEMBLY_TOL || error("native $label assembly is not Hermitian: defect=$defect")
    matrix .= (matrix .+ matrix') ./ 2
    matrix[abs.(matrix) .< drop_tol] .= 0.0
    return sparse(matrix), defect
end

"""Build density, gradient, field, and the frozen full O(5) Hamiltonian.

Returns a named tuple with `.basis`, `.density`, `.gradient`, `.field`,
`.full`, and both `.projection`/`.projection_report`.  Term matrices are the
unweighted FuzzifiED physical terms; `.full` uses the frozen coefficients
`1.0`, `-0.197`, and `-0.0985`.
"""
function build_native_exact_l(N::Integer; sector::AbstractString="00p",
    ell::Integer=0, projection_tol::Real=PROJECTION_TOL,
    drop_tol::Real=1.0e-14)
    projection_tol == PROJECTION_TOL ||
        error("projection tolerance is frozen at $PROJECTION_TOL")
    N = _check_scope(N, sector, ell)
    basis = _native_basis(N; sector=sector, ell=Int(ell))
    expected = N == 4 ? 20 : 284
    basis.dim == expected || error("native basis dimension $(basis.dim) != $expected")
    coefficients = project_fuzzified_coefficients(N; sector=sector, ell=ell)
    orb = J.orbit(N)

    groups = Dict{NTuple{NFLAVOURS,Int},Vector{Int}}()
    for (i, state) in enumerate(basis.states)
        push!(get!(() -> Int[], groups, state.occupation), i)
    end
    amplitudes = [_coupled_amplitudes(state, 2Int(ell)) for state in basis.states]

    density = zeros(basis.dim, basis.dim)
    gradient = zeros(basis.dim, basis.dim)
    field = zeros(basis.dim, basis.dim)
    for (i, state) in enumerate(basis.states)
        density[i, i] += sum(coefficients.density_one[f] * state.occupation[f]
                             for f in 1:NFLAVOURS)
        gradient[i, i] += sum(coefficients.gradient_one[f] * state.occupation[f]
                              for f in 1:NFLAVOURS)
        field[i, i] += sum(coefficients.field_one[f] * state.occupation[f]
                           for f in 1:NFLAVOURS)
    end
    for (pair, table) in coefficients.density_cross
        _add_cross!(density, basis, groups, amplitudes, orb, pair, table)
    end
    for (pair, table) in coefficients.gradient_cross
        _add_cross!(gradient, basis, groups, amplitudes, orb, pair, table)
    end
    for pair in ((1, 2), (3, 4))
        _add_transfer_distinct!(gradient, basis, groups, amplitudes, orb,
                                pair, coefficients.transfer[pair])
    end
    _add_transfer_same!(gradient, basis, groups, amplitudes, orb,
                        coefficients.transfer[(5, 5)])

    density_sparse, density_defect = _sparsify_symmetric(
        density, "density"; drop_tol=Float64(drop_tol))
    gradient_sparse, gradient_defect = _sparsify_symmetric(
        gradient, "gradient"; drop_tol=Float64(drop_tol))
    field_sparse, field_defect = _sparsify_symmetric(
        field, "field"; drop_tol=Float64(drop_tol))
    full = DENSITY_COEFFICIENT .* density_sparse .+
           GRADIENT_COEFFICIENT .* gradient_sparse .+
           FIELD_COEFFICIENT .* field_sparse

    projection = copy(coefficients.report)
    projection["assembly_hermiticity_defects"] = Dict(
        "density" => density_defect,
        "gradient" => gradient_defect,
        "field" => field_defect)
    projection["basis_dimension"] = basis.dim
    projection["native_exact_l_dimension"] = basis.dim
    projection["expected_basis_dimension"] = expected
    projection["basis_dimension_match"] = true
    projection["native_exact_l_basis"] = true
    projection["full_mscheme_constructed"] = false
    projection["coefficients"] = Dict(
        "density" => DENSITY_COEFFICIENT,
        "gradient" => GRADIENT_COEFFICIENT,
        "field" => FIELD_COEFFICIENT)

    return (basis=basis, dimension=basis.dim,
        density=density_sparse, gradient=gradient_sparse,
        field=field_sparse, full=sparse(full), projection=projection,
        projection_report=projection, projected_coefficients=coefficients,
        projection_residuals=(maximum=projection["maximum_residual"],
                              tolerance=projection["tolerance"]),
        coefficients=(density=DENSITY_COEFFICIENT,
                      gradient=GRADIENT_COEFFICIENT,
                      field=FIELD_COEFFICIENT))
end

build_native_exact_l_full_cpu(args...; kwargs...) =
    build_native_exact_l(args...; kwargs...)

native_exact_l_term_matrices(args...; kwargs...) =
    build_native_exact_l(args...; kwargs...)

end # module
