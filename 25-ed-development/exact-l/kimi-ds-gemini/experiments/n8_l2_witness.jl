"""
    N8L2Witness

Small, read-only DQCP witness for an exact-L state. It streams one vector from
`SO5DQCP.BlockLazySector` coordinates into a bounded dictionary of raw Fock
occupation masks at `two_M == 0`, then applies the independent bit-level
orbital `L+` and its adjoint. No legacy source, runner, or output file is read
or modified.

The default work limits deliberately make this a prototype, not an admitted
N=8 production route. A failure to fit the limits is reported as an error
before the corresponding allocation/work loop proceeds.
"""
module N8L2Witness

using LinearAlgebra
using SHA
import FuzzySphereCore
import SO5DQCP

export RawFockVector, lift_m0, apply_lplus, apply_lminus, apply_l2_m0,
       measure_l2_witness, measure_factorized_l2_witness,
       measure_factorized_l2_space

const DEFAULT_MAX_FOCK_STATES = 250_000
const DEFAULT_MAX_CHANNEL_COORDINATES = 250_000
const DEFAULT_MAX_LIFT_TERMS = 2_000_000
const DEFAULT_MAX_ACTION_TERMS = 2_000_000
const DEFAULT_MAX_FACTOR_LEAF_ENTRIES = 2_000_000
const DEFAULT_MAX_FACTOR_CG_ENTRIES = 10_000_000
const DEFAULT_MAX_FACTOR_ACTION_TERMS = 2_000_000
const WITNESS_SOURCE_FILE = @__FILE__

"""A single raw-Fock vector stored as nonzero mask amplitudes."""
struct RawFockVector{T<:Number}
    N::Int
    q1::Int
    q2::Int
    two_M::Int
    amplitudes::Dict{Int,T}
end

Base.length(v::RawFockVector) = length(v.amplitudes)
Base.eltype(::Type{RawFockVector{T}}) where {T} = T
Base.getindex(v::RawFockVector{T}, mask::Integer) where {T} =
    get(v.amplitudes, Int(mask), zero(T))

function _positive_limit(name::AbstractString, value::Integer)
    value > 0 || throw(ArgumentError("$name must be positive"))
    Int(value)
end

function _validate_sector(s::SO5DQCP.BlockLazySector, x::AbstractVector)
    2 <= s.N <= 15 || throw(ArgumentError("raw Fock witness requires 2 <= N <= 15"))
    s.two_L >= 0 && iseven(s.two_L) ||
        throw(ArgumentError("DQCP witness requires a nonnegative integer-L sector"))
    length(x) == s.dim || throw(DimensionMismatch(
        "exact-L vector has length $(length(x)); sector dimension is $(s.dim)"))
    all(isfinite, x) || throw(ArgumentError("exact-L vector must contain only finite values"))
    nothing
end

function _add_amplitude!(out::Dict{Int,T}, mask::Int, amplitude,
                         max_fock_states::Int, stage::AbstractString) where {T}
    iszero(amplitude) && return nothing
    if haskey(out, mask)
        combined = out[mask] + convert(T, amplitude)
        if iszero(combined)
            delete!(out, mask)
        else
            out[mask] = combined
        end
    else
        length(out) < max_fock_states || throw(ArgumentError(
            "$stage exceeded max_fock_states=$max_fock_states; " *
            "the bounded raw-Fock prototype stopped before adding another state"))
        out[mask] = convert(T, amplitude)
    end
    nothing
end

"""
    lift_m0(s, x; max_fock_states=250_000,
            max_channel_coordinates=250_000, max_lift_terms=2_000_000)

Stream the one exact-L vector `x` from a full `BlockLazySector` coordinate
vector to raw Fock occupations with `two_M == 0`. The channel and magnetic
components are visited one at a time; a dense raw-by-exact-L isometry is never
formed. The returned dictionary contains only states reached by the lift.

`x` must have length `s.dim`. Compact solver coordinates must first be lifted
through their compact isometry by the caller. The three limits cap distinct raw
masks, the largest channel-coordinate dot product, and total leaf-state
products visited, respectively.
"""
function lift_m0(s::SO5DQCP.BlockLazySector, x::AbstractVector{<:Number};
                 max_fock_states::Integer=DEFAULT_MAX_FOCK_STATES,
                 max_channel_coordinates::Integer=DEFAULT_MAX_CHANNEL_COORDINATES,
                 max_lift_terms::Integer=DEFAULT_MAX_LIFT_TERMS)
    _validate_sector(s, x)
    state_limit = _positive_limit("max_fock_states", max_fock_states)
    coordinate_limit = _positive_limit("max_channel_coordinates", max_channel_coordinates)
    term_limit = _positive_limit("max_lift_terms", max_lift_terms)

    tower = s.transition_sector.tower
    value_type = promote_type(Float64, typeof(first(x)))
    raw = Dict{Int,value_type}()
    terms_visited = 0

    for c in s.channels
        channel_dim = SO5DQCP.channel_size(c)
        channel_dim <= coordinate_limit || throw(ArgumentError(
            "channel coordinate dimension $channel_dim exceeds " *
            "max_channel_coordinates=$coordinate_limit"))
        channel_coordinates = @view x[c.offset+1:c.offset+channel_dim]
        occupations = (c.n1, c.n3, c.n2, c.n4)
        angular_momenta = (c.two_J1, c.two_J3, c.two_J2, c.two_J4)

        for m1 in -angular_momenta[1]:2:angular_momenta[1],
            m3 in -angular_momenta[2]:2:angular_momenta[2],
            m2 in -angular_momenta[3]:2:angular_momenta[3]
            m4 = -m1 - m3 - m2
            abs(m4) <= angular_momenta[4] &&
                iseven(angular_momenta[4] - m4) || continue
            magnetic = (m1, m3, m2, m4)

            coefficient =
                SO5DQCP.cg(angular_momenta[1], m1,
                           angular_momenta[2], m3, c.two_J13, m1 + m3) *
                SO5DQCP.cg(angular_momenta[3], m2,
                           angular_momenta[4], m4, c.two_J24, m2 + m4) *
                SO5DQCP.cg(c.two_J13, m1 + m3,
                           c.two_J24, m2 + m4, s.two_L, 0)
            iszero(coefficient) && continue

            leaf_masks = ntuple(a ->
                get(SO5DQCP.blocks(tower, occupations[a]), magnetic[a], Int[]), 4)
            any(isempty, leaf_masks) && throw(ErrorException(
                "nonzero angular coupling has an empty one-tower magnetic block"))
            leaf_isometries = ntuple(a ->
                SO5DQCP.leaf_states(tower, occupations[a],
                                    angular_momenta[a], magnetic[a]), 4)

            tuple_terms = prod(length, leaf_masks)
            terms_visited + tuple_terms <= term_limit || throw(ArgumentError(
                "lift exceeded max_lift_terms=$term_limit; " *
                "the bounded raw-Fock prototype stopped before this magnetic component"))
            terms_visited += tuple_terms

            # Tensor order matches FourChannel: n1, n3, n2, n4, with the last
            # factor fastest. Only one channel/magnetic component is live here.
            for i1 in eachindex(leaf_masks[1]), i3 in eachindex(leaf_masks[2]),
                i2 in eachindex(leaf_masks[3]), i4 in eachindex(leaf_masks[4])
                mask, sign = SO5DQCP.leaf_product_global(s.N,
                    leaf_masks[1][i1], leaf_masks[2][i3],
                    leaf_masks[3][i2], leaf_masks[4][i4])
                channel_row = kron(view(leaf_isometries[1], i1, :),
                                   view(leaf_isometries[2], i3, :),
                                   view(leaf_isometries[3], i2, :),
                                   view(leaf_isometries[4], i4, :))
                amplitude = coefficient * sign * dot(channel_row, channel_coordinates)
                _add_amplitude!(raw, mask, amplitude, state_limit, "M=0 lift")
            end
        end
    end

    RawFockVector(s.N, s.q1, s.q2, 0, raw)
end

function _validate_raw(v::RawFockVector)
    2 <= v.N <= 15 || throw(ArgumentError("raw Fock witness requires 2 <= N <= 15"))
    bit_limit = 1 << (4 * v.N)
    for mask in keys(v.amplitudes)
        0 <= mask < bit_limit || throw(ArgumentError("invalid occupation mask $mask"))
    end
    nothing
end

function _apply_fermions(mask::Int, ops)
    sign = 1
    for (create, orbital) in Iterators.reverse(ops)
        bit = 1 << orbital
        occupied = (mask & bit) != 0
        occupied == create && return 0, 0
        isodd(count_ones(mask & (bit - 1))) && (sign = -sign)
        mask = create ? (mask | bit) : (mask & ~bit)
    end
    mask, sign
end

function _apply_ladder(v::RawFockVector, raise::Bool;
                       max_fock_states::Integer=DEFAULT_MAX_FOCK_STATES,
                       max_action_terms::Integer=DEFAULT_MAX_ACTION_TERMS)
    _validate_raw(v)
    state_limit = _positive_limit("max_fock_states", max_fock_states)
    action_limit = _positive_limit("max_action_terms", max_action_terms)
    estimated_terms = Int128(length(v)) * 4 * (v.N - 1)
    estimated_terms <= action_limit || throw(ArgumentError(
        "ladder action requires up to $estimated_terms orbital transitions, " *
        "exceeding max_action_terms=$action_limit"))

    T = eltype(typeof(v))
    out = Dict{Int,T}()
    for (mask, amplitude) in v.amplitudes
        for k in 0:v.N-2, flavor in 0:3
            low_orbital = 4k + flavor
            high_orbital = 4(k + 1) + flavor
            source, target = raise ? (low_orbital, high_orbital) :
                                     (high_orbital, low_orbital)
            result, sign = _apply_fermions(mask,
                ((true, target), (false, source)))
            sign == 0 && continue
            orbital_factor = sqrt((v.N - 1 - k) * (k + 1))
            _add_amplitude!(out, result,
                orbital_factor * sign * amplitude, state_limit,
                raise ? "L+ action" : "L+ adjoint action")
        end
    end

    RawFockVector(v.N, v.q1, v.q2, v.two_M + (raise ? 2 : -2), out)
end

"""Apply the raw-Fock orbital raising operator, with doubled-M shift +2."""
apply_lplus(v::RawFockVector; kwargs...) = _apply_ladder(v, true; kwargs...)

"""Apply the raw-Fock adjoint of `L+`, with doubled-M shift -2."""
apply_lminus(v::RawFockVector; kwargs...) = _apply_ladder(v, false; kwargs...)

"""
    apply_l2_m0(v; max_fock_states=250_000, max_action_terms=2_000_000)

Apply raw `L²` to an `M=0` vector as `L+† L+`. Other magnetic sectors are
rejected so the omitted `M(M+1)` term cannot be mistaken for a full Casimir.
"""
function apply_l2_m0(v::RawFockVector;
                     max_fock_states::Integer=DEFAULT_MAX_FOCK_STATES,
                     max_action_terms::Integer=DEFAULT_MAX_ACTION_TERMS)
    v.two_M == 0 || throw(ArgumentError("L+†L+ alone is L² only at M=0"))
    raised = apply_lplus(v; max_fock_states, max_action_terms)
    lowered = apply_lminus(raised; max_fock_states, max_action_terms)
    lowered.two_M == 0 || error("internal doubled-M bookkeeping failure")
    lowered
end

function _raw_norm(v::RawFockVector)
    sqrt(sum(abs2, values(v.amplitudes); init=0.0))
end

function _raw_inner(a::RawFockVector, b::RawFockVector)
    (a.N, a.q1, a.q2, a.two_M) == (b.N, b.q1, b.q2, b.two_M) ||
        throw(DimensionMismatch("raw Fock vectors occupy different sectors"))
    T = promote_type(eltype(typeof(a)), eltype(typeof(b)))
    total = zero(T)
    for (mask, amplitude) in a.amplitudes
        total += conj(amplitude) * get(b.amplitudes, mask, zero(eltype(typeof(b))))
    end
    total
end

function _residual_norm(v::RawFockVector, l2v::RawFockVector, eigenvalue::Real)
    total = 0.0
    for (mask, amplitude) in v.amplitudes
        delta = get(l2v.amplitudes, mask, zero(eltype(typeof(l2v)))) - eigenvalue * amplitude
        total += abs2(delta)
    end
    for (mask, amplitude) in l2v.amplitudes
        haskey(v.amplitudes, mask) && continue
        total += abs2(amplitude)
    end
    sqrt(total)
end

"""
    measure_l2_witness(s, x; residual_tolerance=5e-7, ...)

Lift one full exact-L state, measure `||L²v-L(L+1)v||/||v||` in raw Fock
M=0, and return a compact metric record. `status` is `:passed`, `:failed`, or
`:not_measured_zero_vector`; the input is never normalized or modified.
"""
function measure_l2_witness(s::SO5DQCP.BlockLazySector,
                            x::AbstractVector{<:Number};
                            residual_tolerance::Real=5e-7,
                            max_fock_states::Integer=DEFAULT_MAX_FOCK_STATES,
                            max_channel_coordinates::Integer=DEFAULT_MAX_CHANNEL_COORDINATES,
                            max_lift_terms::Integer=DEFAULT_MAX_LIFT_TERMS,
                            max_action_terms::Integer=DEFAULT_MAX_ACTION_TERMS)
    isfinite(residual_tolerance) && residual_tolerance > 0 ||
        throw(ArgumentError("residual_tolerance must be finite and positive"))
    raw = lift_m0(s, x; max_fock_states, max_channel_coordinates, max_lift_terms)
    l2v = apply_l2_m0(raw; max_fock_states, max_action_terms)

    ell = s.two_L ÷ 2
    expected = Float64(ell * (ell + 1))
    raw_norm = _raw_norm(raw)
    absolute_residual = _residual_norm(raw, l2v, expected)
    normalized_residual = raw_norm == 0.0 ? NaN : absolute_residual / raw_norm
    quotient = raw_norm == 0.0 ? NaN : real(_raw_inner(raw, l2v) / raw_norm^2)
    status = raw_norm == 0.0 ? :not_measured_zero_vector :
             normalized_residual <= residual_tolerance ? :passed : :failed

    (; status, N=s.N, q1=s.q1, q2=s.q2, ell,
       two_M=raw.two_M, expected_l2=expected, measured_l2=quotient,
       input_norm=norm(x), raw_norm, isometry_norm_defect=abs(raw_norm - norm(x)),
       absolute_residual, normalized_residual, residual_tolerance,
       raw_fock_states=length(raw), l2_fock_states=length(l2v),
       basis="raw_fock_M0", action="L+_adjoint_times_L+")
end

# The following audit never constructs the four-flavor raw vector.  It
# checks the small one-flavor occupation blocks and the magnetic CG maps, then
# composes their measured operator defects.  Direct-sum maxima are used only
# across orthogonal (n,M) or spin-pair labels; tensor and composition errors
# use the norm inequalities documented in measure_factorized_l2_witness.
_twice_valid(j::Int, m::Int) = abs(m) <= j && iseven(j - m)
_spin_raise_coef(j::Int, m::Int) =
    (m <= j && m >= -j && iseven(j - m)) ?
        sqrt(max(0.0, Float64((j - m) * (j + m + 2)) / 4.0)) : 0.0

function _factor_opnorm(A::AbstractMatrix; scale::Real=1.0)
    magnitude = isempty(A) ? 0.0 : opnorm(A, 2)
    # SVD/operator-norm arithmetic is floating point, not interval arithmetic.
    # Keep a visible roundoff allowance in every reported defect; this is not
    # an interval enclosure.
    magnitude + 512eps(Float64) * max(1.0, Float64(scale))
end
_factor_norm(A::AbstractMatrix) = isempty(A) ? 0.0 : opnorm(A, 2)

function _gram_defect(U::AbstractMatrix)
    size(U, 1) == size(U, 2) || return Inf
    isempty(U) && return 0.0
    G = Matrix(U' * U)
    for i in axes(G, 1)
        G[i, i] -= 1.0
    end
    _factor_opnorm(G; scale=_factor_norm(U)^2 + 1.0)
end

function _leaf_bundle(tower::SO5DQCP.Tower, n::Int, M::Int, multiplets)
    masks = get(SO5DQCP.blocks(tower, n), M, Int[])
    js = sort!([J for J in keys(multiplets) if _twice_valid(J, M)])
    ranges = Dict{Int,UnitRange{Int}}()
    pieces = Matrix{Float64}[]
    cursor = 1
    for J in js
        U = SO5DQCP.leaf_states(tower, n, J, M)
        size(U, 1) == length(masks) || error("leaf row basis mismatch for (n,J,M)=($n,$J,$M)")
        expected = multiplets[J]
        size(U, 2) == expected || error("leaf multiplicity mismatch for (n,J,M)=($n,$J,$M)")
        ranges[J] = cursor:(cursor + expected - 1)
        cursor += expected
        push!(pieces, U)
    end
    Uall = isempty(pieces) ? zeros(Float64, length(masks), 0) : hcat(pieces...)
    size(Uall, 2) == length(masks) || error(
        "tower leaves do not span raw (n,M)=($n,$M): " *
        "$(size(Uall,2)) columns for $(length(masks)) masks")
    (; masks, U=Uall, ranges, js)
end

function _independent_occupation_blocks(N::Int)
    expected = [Dict{Int,Vector{Int}}() for _ in 0:N]
    for mask in 0:((1 << N) - 1)
        n = count_ones(mask)
        two_M = 0
        bits = mask
        while bits != 0
            k = trailing_zeros(bits)
            two_M += 2k - N + 1
            bits &= bits - 1
        end
        push!(get!(() -> Int[], expected[n + 1], two_M), mask)
    end
    foreach(masks_by_M -> foreach(sort!, values(masks_by_M)), expected)
    expected
end

function _validated_occupation_blocks(tower::SO5DQCP.Tower, N::Int)
    tower.N == N || throw(DimensionMismatch("tower has another N"))
    tower.two_j == N - 1 || throw(DimensionMismatch(
        "factorized L2 witness requires the physical one-body two_j=N-1"))
    expected = _independent_occupation_blocks(N)
    actual = [SO5DQCP.blocks(tower, n) for n in 0:N]
    for n in 0:N
        actual_n = actual[n + 1]
        expected_n = expected[n + 1]
        Set(keys(actual_n)) == Set(keys(expected_n)) || error(
            "tower (n,M) keys differ from independent occupation enumeration at n=$n")
        for two_M in keys(expected_n)
            masks = actual_n[two_M]
            length(masks) == length(unique(masks)) || error(
                "tower blocks contain duplicate occupation masks at (n,M)=($n,$two_M)")
            sort(copy(masks)) == expected_n[two_M] || error(
                "tower occupation masks differ from independent enumeration at (n,M)=($n,$two_M)")
        end
    end
    expected
end

function _local_lplus_matrix(N::Int, source_masks::Vector{Int}, target_masks::Vector{Int})
    index = Dict(mask => i for (i, mask) in enumerate(target_masks))
    A = zeros(Float64, length(target_masks), length(source_masks))
    for (col, mask) in enumerate(source_masks), k in 0:N-2
        output, sign = _apply_fermions(mask, ((true, k + 1), (false, k)))
        sign == 0 && continue
        row = get(index, output, 0)
        row != 0 || error("single-flavor L+ left its raw (n,M) block")
        A[row, col] += sqrt((N - 1 - k) * (k + 1)) * sign
    end
    A
end

function _pad_leaf_columns(source, target, target_rows::Int)
    padded = zeros(Float64, target_rows, size(source.U, 2))
    for (J, source_range) in source.ranges
        target_range = get(target.ranges, J, nothing)
        target_range === nothing && continue
        length(target_range) == length(source_range) ||
            error("leaf multiplicity changed between magnetic blocks")
        padded[:, source_range] .= target.U[:, target_range]
    end
    padded
end

function _local_factor_metrics(tower::SO5DQCP.Tower, N::Int;
                               max_leaf_entries::Int, max_action_terms::Int)
    all_blocks = _validated_occupation_blocks(tower, N)
    mask_count = sum(length(masks) for blocks_n in all_blocks for masks in values(blocks_n))
    mask_count == (1 << N) || error("independent single-flavor mask enumeration is incomplete")
    action_terms = Int128(mask_count) * (N - 1)
    action_terms <= max_action_terms || throw(ArgumentError(
        "factorized single-flavor action budget exceeded: $action_terms > $max_action_terms"))

    multiplets_by_n = [SO5DQCP.multiplets(tower, n) for n in 0:N]
    leaf_entries = Int128(0)
    for n in 0:N, masks in values(all_blocks[n + 1])
        leaf_entries += Int128(length(masks))^2
        leaf_entries <= max_leaf_entries || throw(ArgumentError(
            "factorized leaf matrix budget exceeded before construction: " *
            "$leaf_entries > $max_leaf_entries"))
    end

    bundles = Dict{NTuple{2,Int},Any}()
    leaf_gram = 0.0
    leaf_plus = 0.0
    leaf_minus = 0.0
    leaf_plus_norm = 0.0
    bundle_count = 0
    leaf_multiplicities = Dict{NTuple{2,Int},Int}()
    for n in 0:N
        multiplets = multiplets_by_n[n + 1]
        blocks_n = all_blocks[n + 1]
        for M in sort!(collect(keys(blocks_n)))
            bundle = _leaf_bundle(tower, n, M, multiplets)
            bundles[(n, M)] = bundle
            bundle_count += 1
            leaf_gram = max(leaf_gram, _gram_defect(bundle.U))
            for (J, columns) in bundle.ranges
                key = (n, J)
                multiplicity = length(columns)
                if haskey(leaf_multiplicities, key)
                    leaf_multiplicities[key] == multiplicity || error(
                        "leaf multiplicity changes with M for (n,J)=($n,$J)")
                else
                    leaf_multiplicities[key] = multiplicity
                end
            end
        end
    end

    for n in 0:N
        blocks_n = all_blocks[n + 1]
        for M in sort!(collect(keys(blocks_n)))
            source = bundles[(n, M)]
            target = get(bundles, (n, M + 2), nothing)
            target_masks = target === nothing ? Int[] : target.masks
            Aplus = _local_lplus_matrix(N, source.masks, target_masks)
            leaf_plus_norm = max(leaf_plus_norm, _factor_opnorm(Aplus))

            # One source column per leaf multiplicity copy; highest-weight
            # columns absent at M+2 have exactly zero ladder coefficient.
            padded_next = target === nothing ?
                zeros(Float64, 0, size(source.U, 2)) :
                _pad_leaf_columns(source, target, length(target_masks))
            alphas = Float64[]
            for J in source.js
                append!(alphas, fill(_spin_raise_coef(J, M), length(source.ranges[J])))
            end
            Dplus = Diagonal(alphas)
            Rplus = Aplus * source.U - padded_next * Dplus
            plus_scale = _factor_opnorm(Aplus) * max(1.0, _factor_norm(source.U)) +
                         max(1.0, _factor_norm(padded_next)) * max(1.0, _factor_norm(Dplus))
            leaf_plus = max(leaf_plus, _factor_opnorm(Rplus; scale=plus_scale))

            target === nothing && continue
            padded_source = _pad_leaf_columns(target, source, length(source.masks))
            target_alphas = Float64[]
            for J in target.js
                append!(target_alphas, fill(_spin_raise_coef(J, M), length(target.ranges[J])))
            end
            Dminus = Diagonal(target_alphas)
            Rminus = Aplus' * target.U - padded_source * Dminus
            minus_scale = _factor_opnorm(Aplus) * max(1.0, _factor_norm(target.U)) +
                          max(1.0, _factor_norm(padded_source)) * max(1.0, _factor_norm(Dminus))
            leaf_minus = max(leaf_minus, _factor_opnorm(Rminus; scale=minus_scale))
        end
    end

    (; gram=leaf_gram, plus=leaf_plus, minus=leaf_minus,
       plus_norm=leaf_plus_norm, mask_count, action_terms=Int(action_terms),
       matrix_entries=Int(leaf_entries), bundle_count, leaf_multiplicities)
end

function _allowed_coupled_spins(j1::Int, j2::Int, M::Int)
    [J for J in abs(j1 - j2):2:(j1 + j2) if _twice_valid(J, M)]
end

function _magnetic_pairs(j1::Int, j2::Int, M::Int)
    pairs = Tuple{Int,Int}[]
    for m1 in -j1:2:j1
        m2 = M - m1
        _twice_valid(j2, m2) && push!(pairs, (m1, m2))
    end
    pairs
end

function _cg_matrix(j1::Int, j2::Int, M::Int,
                    pairs::Vector{Tuple{Int,Int}}, Js::Vector{Int})
    C = zeros(Float64, length(pairs), length(Js))
    for (row, (m1, m2)) in enumerate(pairs), (col, J) in enumerate(Js)
        C[row, col] = SO5DQCP.cg(j1, m1, j2, m2, J, M)
    end
    C
end

function _pair_lplus_matrix(j1::Int, j2::Int,
                            source::Vector{Tuple{Int,Int}},
                            target::Vector{Tuple{Int,Int}})
    index = Dict(pair => i for (i, pair) in enumerate(target))
    A = zeros(Float64, length(target), length(source))
    for (col, (m1, m2)) in enumerate(source)
        a1 = _spin_raise_coef(j1, m1)
        if a1 != 0.0
            row = get(index, (m1 + 2, m2), 0)
            row != 0 || error("j1 raising left its fixed-total-M product basis")
            A[row, col] += a1
        end
        a2 = _spin_raise_coef(j2, m2)
        if a2 != 0.0
            row = get(index, (m1, m2 + 2), 0)
            row != 0 || error("j2 raising left its fixed-total-M product basis")
            A[row, col] += a2
        end
    end
    A
end

function _cg_pair_metrics(j1::Int, j2::Int, entry_budget::Base.RefValue{Int},
                          max_cg_entries::Int, action_budget::Base.RefValue{Int},
                          max_action_terms::Int)
    total = j1 + j2
    gram = plus = minus = 0.0
    entries = 0
    action_terms = 0
    family_count = 0
    for M in -total:2:total
        pairs = _magnetic_pairs(j1, j2, M)
        Js = _allowed_coupled_spins(j1, j2, M)
        size_now = Int128(length(pairs)) * length(Js)
        entry_budget[] + size_now <= max_cg_entries || throw(ArgumentError(
            "CG matrix budget exceeded before allocation: " *
            "$(entry_budget[] + size_now) > $max_cg_entries"))
        entry_budget[] += Int(size_now)
        entries += Int(size_now)
        C = _cg_matrix(j1, j2, M, pairs, Js)
        gram = max(gram, _gram_defect(C))
        family_count += 1

        M + 2 > total && continue
        next_pairs = _magnetic_pairs(j1, j2, M + 2)
        next_Js = _allowed_coupled_spins(j1, j2, M + 2)
        next_size = Int128(length(next_pairs)) * length(next_Js)
        entry_budget[] + next_size <= max_cg_entries || throw(ArgumentError(
            "CG matrix budget exceeded before allocation: " *
            "$(entry_budget[] + next_size) > $max_cg_entries"))
        entry_budget[] += Int(next_size)
        entries += Int(next_size)
        Cnext = _cg_matrix(j1, j2, M + 2, next_pairs, next_Js)

        candidate = Int128(length(pairs)) * 2
        action_budget[] + candidate <= max_action_terms || throw(ArgumentError(
            "CG ladder action budget exceeded: " *
            "$(action_budget[] + candidate) > $max_action_terms"))
        action_budget[] += Int(candidate)
        action_terms += Int(candidate)
        padded_entries = Int128(length(next_pairs)) * length(Js) +
                         Int128(length(pairs)) * length(next_Js) +
                         Int128(length(next_pairs)) * length(pairs)
        entry_budget[] + padded_entries <= max_cg_entries || throw(ArgumentError(
            "CG ladder matrix budget exceeded before allocation: " *
            "$(entry_budget[] + padded_entries) > $max_cg_entries"))
        entry_budget[] += Int(padded_entries)
        entries += Int(padded_entries)
        Aplus = _pair_lplus_matrix(j1, j2, pairs, next_pairs)
        Cnext_padded = zeros(Float64, length(next_pairs), length(Js))
        next_column = Dict(J => i for (i, J) in enumerate(next_Js))
        for (col, J) in enumerate(Js)
            source_col = get(next_column, J, 0)
            source_col == 0 && continue
            Cnext_padded[:, col] .= Cnext[:, source_col]
        end
        Ccurrent_padded = zeros(Float64, length(pairs), length(next_Js))
        current_column = Dict(J => i for (i, J) in enumerate(Js))
        for (col, J) in enumerate(next_Js)
            source_col = get(current_column, J, 0)
            source_col == 0 && continue
            Ccurrent_padded[:, col] .= C[:, source_col]
        end
        alpha_source = Diagonal([_spin_raise_coef(J, M) for J in Js])
        alpha_target = Diagonal([_spin_raise_coef(J, M) for J in next_Js])
        Rplus = Aplus * C - Cnext_padded * alpha_source
        Rminus = Aplus' * Cnext - Ccurrent_padded * alpha_target
        plus_scale = _factor_opnorm(Aplus) * max(1.0, _factor_norm(C)) +
                     max(1.0, _factor_norm(Cnext_padded)) * max(1.0, _factor_norm(alpha_source))
        minus_scale = _factor_opnorm(Aplus) * max(1.0, _factor_norm(Cnext)) +
                      max(1.0, _factor_norm(Ccurrent_padded)) * max(1.0, _factor_norm(alpha_target))
        plus = max(plus, _factor_opnorm(Rplus; scale=plus_scale))
        minus = max(minus, _factor_opnorm(Rminus; scale=minus_scale))
    end
    (; gram, plus, minus, entries, action_terms, family_count)
end

function _validate_channel_coverage(channels, N::Int, q1::Int, q2::Int,
                                    two_L::Int, dim::Int, max_channels::Int)
    seen = Set{NTuple{10,Int}}()
    pair13 = Set{NTuple{2,Int}}()
    pair24 = Set{NTuple{2,Int}}()
    outer = Set{NTuple{2,Int}}()
    offset = 0
    for c in channels
        key = SO5DQCP.channel_key(c)
        key in seen && error("duplicate exact-L channel")
        push!(seen, key)
        length(seen) <= max_channels || throw(ArgumentError(
            "channel coverage budget exceeded before CG verification"))
        c.offset == offset || error("exact-L channel offsets are not contiguous")
        c.n1 + c.n3 + c.n2 + c.n4 == 2N || error("channel particle count mismatch")
        c.n1 - c.n3 == q1 || error("channel q1 mismatch")
        c.n2 - c.n4 == q2 || error("channel q2 mismatch")
        abs(c.two_J1 - c.two_J3) <= c.two_J13 <= c.two_J1 + c.two_J3 ||
            error("invalid first intermediate spin in channel")
        abs(c.two_J2 - c.two_J4) <= c.two_J24 <= c.two_J2 + c.two_J4 ||
            error("invalid second intermediate spin in channel")
        abs(c.two_J13 - c.two_J24) <= two_L <= c.two_J13 + c.two_J24 ||
            error("invalid total spin in channel")
        iseven(c.two_J1 + c.two_J3 - c.two_J13) || error("invalid first CG parity")
        iseven(c.two_J2 + c.two_J4 - c.two_J24) || error("invalid second CG parity")
        iseven(c.two_J13 + c.two_J24 - two_L) || error("invalid total CG parity")
        push!(pair13, (c.two_J1, c.two_J3))
        push!(pair24, (c.two_J2, c.two_J4))
        push!(outer, (c.two_J13, c.two_J24))
        offset += SO5DQCP.channel_size(c)
    end
    offset == dim || error("channel sizes do not cover exact-L coordinate dimension")
    (; count=length(seen), pair13, pair24, outer)
end

function _validate_channel_multiplicities(channels, leaf_multiplicities)
    checks = 0
    for c in channels
        for (n, J, reported, label) in (
            (c.n1, c.two_J1, c.m1, "m1"),
            (c.n3, c.two_J3, c.m3, "m3"),
            (c.n2, c.two_J2, c.m2, "m2"),
            (c.n4, c.two_J4, c.m4, "m4"))
            expected = get(leaf_multiplicities, (n, J), 0)
            expected > 0 || error(
                "channel $label references absent complete leaf bundle (n,J)=($n,$J)")
            reported == expected || error(
                "channel $label=$reported disagrees with complete leaf bundle " *
                "multiplicity $expected at (n,J)=($n,$J)")
            checks += 1
        end
    end
    checks
end

function _expected_channel_keys(tower::SO5DQCP.Tower, N::Int,
                                q1::Int, q2::Int, two_L::Int, max_channels::Int)
    multiplets = [SO5DQCP.multiplets(tower, n) for n in 0:N]
    expected = Set{NTuple{10,Int}}()
    for n1 in 0:N, n3 in 0:N, n2 in 0:N, n4 in 0:N
        n1 + n3 + n2 + n4 == 2N || continue
        n1 - n3 == q1 || continue
        n2 - n4 == q2 || continue
        j1s = sort!(collect(keys(multiplets[n1 + 1])))
        j3s = sort!(collect(keys(multiplets[n3 + 1])))
        j2s = sort!(collect(keys(multiplets[n2 + 1])))
        j4s = sort!(collect(keys(multiplets[n4 + 1])))
        for J1 in j1s, J3 in j3s, J2 in j2s, J4 in j4s
            for J13 in abs(J1 - J3):2:(J1 + J3), J24 in abs(J2 - J4):2:(J2 + J4)
                abs(J13 - J24) <= two_L <= J13 + J24 || continue
                key = (n1, n3, n2, n4, J1, J3, J2, J4, J13, J24)
                push!(expected, key)
                length(expected) <= max_channels || throw(ArgumentError(
                    "expected channel coverage budget exceeded before allocation"))
            end
        end
    end
    expected
end

function _source_sha256(path::AbstractString)
    isfile(path) || error("required source for factorized witness is missing: $path")
    bytes2hex(SHA.sha256(read(path)))
end

function _factorized_source_hashes()
    so5src = dirname(pathof(SO5DQCP))
    coresrc = dirname(pathof(FuzzySphereCore))
    tower_path = joinpath(so5src, "tower.jl")
    tower_text = read(tower_path, String)
    start = findfirst("function leaf_product_global", tower_text)
    start === nothing && error("leaf_product_global source anchor is missing")
    finish = findnext("\nusing FuzzySphereCore.AngularMomentum", tower_text, last(start) + 1)
    finish === nothing && error("leaf_product_global source terminator is missing")
    leaf_region = tower_text[first(start):prevind(tower_text, first(finish))]
    (; witness=_source_sha256(WITNESS_SOURCE_FILE),
       so5_tower=_source_sha256(tower_path),
       so5_channels=_source_sha256(joinpath(so5src, "channels.jl")),
       so5_blocks=_source_sha256(joinpath(so5src, "blocks.jl")),
       so5_angular_binding=_source_sha256(joinpath(so5src, "angular.jl")),
       angular_momentum=_source_sha256(joinpath(coresrc, "angular_momentum.jl")),
       leaf_product_global=bytes2hex(SHA.sha256(codeunits(leaf_region))))
end

"""
    _measure_factorized_l2_core(N, q1, q2, two_L, tower, channels, dim,
                                 input_norm, explicit_vector_provided; ...)

This shared core audits the complete exact-L channel space through a
factorized raw-occupation intertwiner and reports a floating-point bound
estimate, not a strict interval-arithmetic certificate. For a composition
`A*B`, Gram defects obey
`g(A*B) <= (1+g(B))*g(A)+g(B)`.  Tensor-product Gram defects obey
`g(A⊗B) <= (1+g(A))*(1+g(B))-1`.  The four leaf raising defects obey
`d(sum Jᵢ⁺) <= sumᵢ dᵢ * productⱼ≠ᵢ ||Uⱼ||`; layer defects compose as
`d(A*B) <= d(A)*||B|| + ||A||*d(B)`.  Each direct-sum layer uses the maximum
block norm only across its orthogonal occupation/magnetic or spin-pair labels.

The report is a floating-point operator-bound estimate, not interval arithmetic
or an explicit raw expansion of `x`. The report hashes this witness and the
tower/angular/channel implementations. The independently constructed raw
action is the bit-level single-flavor orbital ladder; leaf and CG maps are
audited over all magnetic blocks and all coupled-spin columns, including
cross-J Gram terms. The separate exhaustive sign/bilinear regression checks
the global mode map for all N=2:4 occupations and spectators.
"""
function _measure_factorized_l2_core(N::Int, q1::Int, q2::Int, two_L::Int,
                                      tower::SO5DQCP.Tower, coordinate_channels,
                                      coordinate_dim::Int, input_norm::Real,
                                      explicit_vector_provided::Bool;
                                      residual_tolerance::Real=5e-7,
                                      isometry_tolerance::Real=1e-8,
                                      max_channels::Integer=250_000,
                                      max_leaf_entries::Integer=DEFAULT_MAX_FACTOR_LEAF_ENTRIES,
                                      max_cg_entries::Integer=DEFAULT_MAX_FACTOR_CG_ENTRIES,
                                      max_action_terms::Integer=DEFAULT_MAX_FACTOR_ACTION_TERMS)
    2 <= N <= 15 || throw(ArgumentError("factorized witness requires 2 <= N <= 15"))
    two_L >= 0 && iseven(two_L) ||
        throw(ArgumentError("factorized witness requires a nonnegative integer-L sector"))
    coordinate_dim > 0 || throw(ArgumentError("factorized witness requires a nonempty exact-L space"))
    tower.N == N && tower.two_j == N - 1 || throw(DimensionMismatch(
        "factorized witness requires a matching physical-N tower"))
    isfinite(input_norm) && input_norm >= 0 ||
        throw(ArgumentError("input norm reference must be finite and nonnegative"))
    isfinite(residual_tolerance) && residual_tolerance > 0 ||
        throw(ArgumentError("residual_tolerance must be finite and positive"))
    isfinite(isometry_tolerance) && isometry_tolerance > 0 ||
        throw(ArgumentError("isometry_tolerance must be finite and positive"))
    channel_limit = _positive_limit("max_channels", max_channels)
    leaf_limit = _positive_limit("max_leaf_entries", max_leaf_entries)
    cg_limit = _positive_limit("max_cg_entries", max_cg_entries)
    action_limit = _positive_limit("max_action_terms", max_action_terms)

    channels = _validate_channel_coverage(
        coordinate_channels, N, q1, q2, two_L, coordinate_dim, channel_limit)
    expected_keys = _expected_channel_keys(tower, N, q1, q2, two_L, channel_limit)
    actual_keys = Set(SO5DQCP.channel_key(c) for c in coordinate_channels)
    channel_set_complete = actual_keys == expected_keys
    channel_set_complete || error(
        "provided channels do not equal the independently enumerated " *
        "complete exact-L channel set (actual=$(length(actual_keys)), " *
        "expected=$(length(expected_keys)))")

    leaf = _local_factor_metrics(tower, N;
        max_leaf_entries=leaf_limit, max_action_terms=action_limit)
    channel_multiplicity_checks =
        _validate_channel_multiplicities(coordinate_channels, leaf.leaf_multiplicities)
    action_budget = Ref(leaf.action_terms)
    cg_entry_budget = Ref(0)
    cg_pair_action_budget = Ref(0)
    cg13 = Any[]
    cg24 = Any[]
    cgout = Any[]
    for (j1, j2) in sort!(collect(channels.pair13))
        push!(cg13, _cg_pair_metrics(j1, j2, cg_entry_budget, cg_limit,
                                     action_budget, action_limit))
    end
    for (j1, j2) in sort!(collect(channels.pair24))
        push!(cg24, _cg_pair_metrics(j1, j2, cg_entry_budget, cg_limit,
                                     action_budget, action_limit))
    end
    for (j1, j2) in sort!(collect(channels.outer))
        push!(cgout, _cg_pair_metrics(j1, j2, cg_entry_budget, cg_limit,
                                      action_budget, action_limit))
    end
    metric_max(metrics, field) = maximum((getproperty(m, field) for m in metrics); init=0.0)
    e13, e24, eout = metric_max(cg13, :gram), metric_max(cg24, :gram), metric_max(cgout, :gram)
    d13p, d24p, douterp = metric_max(cg13, :plus), metric_max(cg24, :plus), metric_max(cgout, :plus)
    d13m, d24m, douterm = metric_max(cg13, :minus), metric_max(cg24, :minus), metric_max(cgout, :minus)

    # Exact operator norm propagation: direct sums -> maxima; tensor products
    # -> products of norms; compositions -> telescoping defect inequality.
    e_leaf_tensor = (1 + leaf.gram)^4 - 1
    e_cg_pair = (1 + e13) * (1 + e24) - 1
    e_cg = (1 + eout) * e_cg_pair + eout
    e_isometry = (1 + e_cg) * e_leaf_tensor + e_cg

    d_cg_pair_plus = d13p * sqrt(1 + e24) + sqrt(1 + e13) * d24p
    d_cg_pair_minus = d13m * sqrt(1 + e24) + sqrt(1 + e13) * d24m
    d_cg_plus = d_cg_pair_plus * sqrt(1 + eout) + sqrt(1 + e_cg_pair) * douterp
    d_cg_minus = d_cg_pair_minus * sqrt(1 + eout) + sqrt(1 + e_cg_pair) * douterm
    d_leaf_tensor_plus = 4 * leaf.plus * (1 + leaf.gram)^(3 / 2)
    d_leaf_tensor_minus = 4 * leaf.minus * (1 + leaf.gram)^(3 / 2)
    d_total_plus = d_leaf_tensor_plus * sqrt(1 + e_cg) +
                   (1 + leaf.gram)^2 * d_cg_plus
    d_total_minus = d_leaf_tensor_minus * sqrt(1 + e_cg) +
                    (1 + leaf.gram)^2 * d_cg_minus

    ell = two_L ÷ 2
    alpha = sqrt(Float64(ell * (ell + 1)))
    global_ladder_norm_bound = Float64(N^2) # 2N particles × one-body norm N/2.
    # At L=0 there is no M=1 vector in the target irrep.  In that case
    # L+T0 itself is the residual and the L2 bound uses only ||L-||*delta+.
    lower_term = two_L == 0 ? 0.0 : alpha * d_total_minus
    unnormalized_l2_bound = global_ladder_norm_bound * d_total_plus + lower_term
    # A deliberately visible numerical pad; this is a floating-point estimate,
    # not a certified interval enclosure.
    roundoff_margin = 1e-10 * max(1.0, global_ladder_norm_bound,
                                  global_ladder_norm_bound * d_total_plus + lower_term)
    unnormalized_l2_bound += roundoff_margin
    normalized_bound = e_isometry < 1 ?
        unnormalized_l2_bound / sqrt(1 - e_isometry) : Inf
    raw_norm_reference = Float64(input_norm)
    raw_norm_lower_bound = e_isometry < 1 ? sqrt(1 - e_isometry) * raw_norm_reference : 0.0
    raw_norm_upper_bound = sqrt(1 + e_isometry) * raw_norm_reference

    failures = String[]
    e_isometry <= isometry_tolerance || push!(failures,
        "full factorized Gram defect exceeds isometry_tolerance")
    normalized_bound <= residual_tolerance || push!(failures,
        "normalized raw L2 operator bound exceeds residual_tolerance")
    status = isempty(failures) ?
        :estimate_within_tolerance : :estimate_exceeds_tolerance
    source_sha256 = _factorized_source_hashes()
    cg_family_count = sum(m.family_count for m in cg13) +
                      sum(m.family_count for m in cg24) +
                      sum(m.family_count for m in cgout)
    (; status, failures, N, q1, q2, two_L, ell,
       expected_l2=Float64(ell * (ell + 1)), input_norm=raw_norm_reference,
       explicit_vector_provided,
       construction_scope=explicit_vector_provided ?
           "BlockLazySector_with_explicit_coordinate_vector" :
           "Tower_plus_four_channels_only_no_transition_tables",
       coordinate_dimension=coordinate_dim,
       production_mapping_verified=false,
       audit_scope="complete_exact_L_coordinate_space_not_production_runner_binding",
       raw_norm_reference, raw_norm_lower_bound, raw_norm_upper_bound,
       isometry_gram_defect_estimate=e_isometry,
       leaf_gram_defect=leaf.gram, leaf_lplus_defect=leaf.plus,
       leaf_lminus_defect=leaf.minus, cg13_gram_defect=e13,
       cg24_gram_defect=e24, cg_outer_gram_defect=eout,
       cg13_lplus_defect=d13p, cg24_lplus_defect=d24p,
       cg_outer_lplus_defect=douterp, cg13_lminus_defect=d13m,
       cg24_lminus_defect=d24m, cg_outer_lminus_defect=douterm,
       leaf_tensor_lplus_defect_bound=d_leaf_tensor_plus,
       leaf_tensor_lminus_defect_bound=d_leaf_tensor_minus,
       cg_tensor_lplus_defect_bound=d_cg_plus,
       cg_tensor_lminus_defect_bound=d_cg_minus,
       total_lplus_defect_bound=d_total_plus,
       total_lminus_defect_bound=d_total_minus,
       global_ladder_norm_bound, unnormalized_l2_residual_bound_estimate=unnormalized_l2_bound,
       normalized_residual_bound_estimate=normalized_bound, roundoff_margin,
       residual_tolerance, isometry_tolerance,
       exact_channel_count=channels.count, expected_channel_count=length(expected_keys),
       channel_set_complete, leaf_magnetic_blocks=leaf.bundle_count,
       leaf_mask_partition_verified=true,
       channel_multiplicity_checks,
       leaf_raw_masks=leaf.mask_count, leaf_action_candidate_terms=leaf.action_terms,
       leaf_matrix_entries=leaf.matrix_entries,
       cg_13_families=length(channels.pair13), cg_24_families=length(channels.pair24),
       cg_outer_families=length(channels.outer), cg_magnetic_families=cg_family_count,
       cg_matrix_entries=cg_entry_budget[], cg_action_candidate_terms=action_budget[] - leaf.action_terms,
       total_action_candidate_terms=action_budget[], max_action_terms=action_limit,
       max_leaf_entries=leaf_limit, max_cg_entries=cg_limit, max_channels=channel_limit,
       basis="raw_occupation_factorized_intertwiner",
       action="independent_bit_level_single_flavor_Lplus_and_adjoint",
       coverage="complete_exact_L_channel_space_all_leaf_M_all_CG_J_columns",
       global_mode_map_validation="independent N=2:4 all-mask/spectator-bilinear regression; source hash binds implementation",
       evidence_kind="floating_point_full_sector_operator_bound_estimate_not_explicit_vector_expansion",
       measured_l2=missing, source_sha256)
end

"""
    measure_factorized_l2_witness(sector, x; ...)

Audit the full exact-L coordinate space of an existing BlockLazySector.
The vector is checked for dimension, finiteness, and norm, but its raw-Fock
amplitudes are not explicitly expanded by this factorized estimate.
"""
function measure_factorized_l2_witness(s::SO5DQCP.BlockLazySector,
                                      x::AbstractVector{<:Number};
                                      residual_tolerance::Real=5e-7,
                                      isometry_tolerance::Real=1e-8,
                                      max_channels::Integer=250_000,
                                      max_leaf_entries::Integer=DEFAULT_MAX_FACTOR_LEAF_ENTRIES,
                                      max_cg_entries::Integer=DEFAULT_MAX_FACTOR_CG_ENTRIES,
                                      max_action_terms::Integer=DEFAULT_MAX_FACTOR_ACTION_TERMS)
    _validate_sector(s, x)
    _measure_factorized_l2_core(s.N, s.q1, s.q2, s.two_L,
        s.transition_sector.tower, s.channels, s.dim, norm(x), true;
        residual_tolerance, isometry_tolerance, max_channels,
        max_leaf_entries, max_cg_entries, max_action_terms)
end

"""
    measure_factorized_l2_space(N; two_L, q1=0, q2=0, ...)

Audit the complete exact-L channel coordinate space using only a Tower and
four_channels. This route does not construct a BlockLazySector, Hamiltonian,
or transition tables, and it does not verify which basis a production runner
actually used. Its norm reference is one because the operator estimate is
uniform over the audited coordinate space.
"""
function measure_factorized_l2_space(N::Integer;
                                     two_L::Integer,
                                     q1::Integer=0,
                                     q2::Integer=0,
                                     tower::SO5DQCP.Tower=SO5DQCP.Tower(Int(N)),
                                     residual_tolerance::Real=5e-7,
                                     isometry_tolerance::Real=1e-8,
                                     max_channels::Integer=250_000,
                                     max_leaf_entries::Integer=DEFAULT_MAX_FACTOR_LEAF_ENTRIES,
                                     max_cg_entries::Integer=DEFAULT_MAX_FACTOR_CG_ENTRIES,
                                     max_action_terms::Integer=DEFAULT_MAX_FACTOR_ACTION_TERMS)
    n = Int(N)
    l = Int(two_L)
    charge1 = Int(q1)
    charge2 = Int(q2)
    2 <= n <= 15 || throw(ArgumentError("factorized space audit requires 2 <= N <= 15"))
    l >= 0 && iseven(l) ||
        throw(ArgumentError("factorized space audit requires a nonnegative integer-L sector"))
    tower.N == n || throw(DimensionMismatch("tower has another N"))
    tower.two_j == n - 1 || throw(DimensionMismatch(
        "factorized space audit requires the physical one-body two_j=N-1"))
    channels, dim = SO5DQCP.four_channels(tower, l, charge1, charge2)
    dim > 0 || throw(ArgumentError("empty exact-L channel space"))
    _measure_factorized_l2_core(n, charge1, charge2, l,
        tower, channels, dim, 1.0, false;
        residual_tolerance, isometry_tolerance, max_channels,
        max_leaf_entries, max_cg_entries, max_action_terms)
end

end # module N8L2Witness
