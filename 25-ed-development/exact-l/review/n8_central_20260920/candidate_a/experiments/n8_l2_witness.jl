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
import SO5DQCP

export RawFockVector, lift_m0, apply_lplus, apply_lminus, apply_l2_m0,
       measure_l2_witness

const DEFAULT_MAX_FOCK_STATES = 250_000
const DEFAULT_MAX_CHANNEL_COORDINATES = 250_000
const DEFAULT_MAX_LIFT_TERMS = 2_000_000
const DEFAULT_MAX_ACTION_TERMS = 2_000_000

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

end # module N8L2Witness
