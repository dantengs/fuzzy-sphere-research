module O5CrossNSeed

using FuzzifiED
using LinearAlgebra

export PairChannel,
       occupation_guided_channels,
       source_flavour_occupations,
       embed_state_n_to_nplus2,
       configuration_qns,
       validate_configuration_sector,
       safe_conf_id

"""One entry of the symmetric SO(5)-singlet/singlet pair metric."""
struct PairChannel
    flavour_a::Int
    flavour_b::Int
    coefficient::ComplexF64
end

"""Return a checked configuration id, or zero when `cf` is absent."""
function safe_conf_id(cfs::Confs, cf::Int64)
    cf < 0 && return 0
    id = GetConfId(cfs, cf)
    return 1 <= id <= cfs.ncf && cfs.conf[id] == cf ? id : 0
end

"""Evaluate all diagonal QNs of a bit configuration."""
function configuration_qns(cf::Int64, qnd::AbstractVector{QNDiag})
    values = Int[]
    for qn in qnd
        length(qn.charge) <= 63 || error("Int64 configurations support at most 63 sites")
        value = 0
        bits = cf
        while bits != 0
            bit = trailing_zeros(bits) + 1
            value += qn.charge[bit]
            bits &= bits - 1
        end
        push!(values, qn.modul > 1 ? mod(value, qn.modul) : value)
    end
    return values
end

"""Check that a configuration has the requested diagonal sector labels."""
function validate_configuration_sector(cf::Int64, secd::AbstractVector{<:Integer},
                                       qnd::AbstractVector{QNDiag})
    length(secd) == length(qnd) || throw(DimensionMismatch("secd and qnd differ in length"))
    wanted = [qn.modul > 1 ? mod(Int(q), qn.modul) : Int(q)
              for (q, qn) in zip(secd, qnd)]
    return configuration_qns(cf, qnd) == wanted
end

function _check_state(basis::Basis, state::AbstractVector)
    length(state) == basis.dim || throw(DimensionMismatch(
        "state length $(length(state)) does not match basis dimension $(basis.dim)"))
    all(isfinite, state) || throw(ArgumentError("state contains non-finite entries"))
    norm(state) > 0 || throw(ArgumentError("state must be nonzero"))
    return nothing
end

"""
    source_flavour_occupations(basis, state; nf=6)

Compute flavour occupations by expanding a symmetry-adapted FuzzifiED `Basis`
state into the configuration basis.  The result is normalized by the state
norm, so its sum is the particle number.
"""
function source_flavour_occupations(basis::Basis, state::AbstractVector; nf::Int=6)
    _check_state(basis, state)
    basis.cfs.no % nf == 0 || throw(ArgumentError("number of sites is not divisible by nf"))
    occupations = zeros(Float64, nf)
    state_norm2 = 0.0
    for id in eachindex(basis.cfs.conf)
        group = basis.cfgr[id]
        group < 1 && continue
        amplitude = state[group] * basis.cffac[id]
        probability = abs2(amplitude)
        state_norm2 += probability
        bits = basis.cfs.conf[id]
        while bits != 0
            site = trailing_zeros(bits) + 1
            occupations[mod(site - 1, nf) + 1] += probability
            bits &= bits - 1
        end
    end
    state_norm2 > 0 || error("state has no weight in the supplied basis")
    return occupations ./ state_norm2
end

"""
    occupation_guided_channels(basis, state; nf=6, relative_sign=1,
                               pair_power=2)

Construct a deterministic internal pair from the low-N occupations.  Flavours
1--5 form the O(5) vector.  In the Cartan weight basis its invariant metric has
nonzero entries (1,2), (2,1), (3,4), (4,3), and (5,5).  Flavour 6 is the O(5)
singlet.  The vector/singlet channel norms are chosen from their measured
low-N occupation fractions.  Because two particles are created, the default
channel propensities are the squared single-particle fractions.  The
`pair_power=1` option recovers direct single-particle weighting.
`relative_sign` permits the physically distinct relative phase to be
benchmarked without changing symmetry labels.
"""
function occupation_guided_channels(basis::Basis, state::AbstractVector;
                                    nf::Int=6, relative_sign::Number=1,
                                    pair_power::Real=2)
    nf == 6 || throw(ArgumentError("the O(5) occupation-guided metric requires nf=6"))
    abs(relative_sign) > 0 || throw(ArgumentError("relative_sign must be nonzero"))
    pair_power > 0 || throw(ArgumentError("pair_power must be positive"))
    occupations = source_flavour_occupations(basis, state; nf=nf)
    total = sum(occupations)
    p_vector = sum(@view occupations[1:5]) / total
    p_singlet = occupations[6] / total
    vector_weight = max(p_vector, 0.0) ^ pair_power
    singlet_weight = max(p_singlet, 0.0) ^ pair_power
    weight_sum = vector_weight + singlet_weight
    weight_sum > 0 || error("occupation-derived pair weights vanish")
    vector_pair_fraction = vector_weight / weight_sum
    singlet_pair_fraction = singlet_weight / weight_sum
    vector_coefficient = sqrt(vector_pair_fraction / 5)
    singlet_coefficient = ComplexF64(relative_sign / abs(relative_sign)) *
                          sqrt(singlet_pair_fraction)
    channels = PairChannel[
        PairChannel(1, 2, vector_coefficient),
        PairChannel(2, 1, vector_coefficient),
        PairChannel(3, 4, vector_coefficient),
        PairChannel(4, 3, vector_coefficient),
        PairChannel(5, 5, vector_coefficient),
        PairChannel(6, 6, singlet_coefficient),
    ]
    return channels, (
        occupations=occupations,
        p_vector=p_vector,
        p_singlet=p_singlet,
        pair_power=Float64(pair_power),
        vector_pair_fraction=vector_pair_fraction,
        singlet_pair_fraction=singlet_pair_fraction,
    )
end

"""Apply `c^dagger_site_a c^dagger_site_b` to a configuration."""
function _create_pair(cf::Int64, site_a::Int, site_b::Int)
    site_a == site_b && return nothing
    result = cf
    sign = 1
    # Operators act right-to-left.
    for site in (site_b, site_a)
        1 <= site <= 63 || throw(ArgumentError("site index $site is outside Int64 range"))
        mask = Int64(1) << (site - 1)
        result & mask != 0 && return nothing
        lower_mask = mask - 1
        isodd(count_ones(result & lower_mask)) && (sign = -sign)
        result |= mask
    end
    return result, sign
end

function _source_config_amplitudes(basis::Basis, state::AbstractVector)
    amplitudes = Tuple{Int64,ComplexF64}[]
    sizehint!(amplitudes, basis.cfs.ncf)
    for id in eachindex(basis.cfs.conf)
        group = basis.cfgr[id]
        group < 1 && continue
        amplitude = ComplexF64(state[group] * basis.cffac[id])
        iszero(amplitude) || push!(amplitudes, (basis.cfs.conf[id], amplitude))
    end
    return amplitudes
end

"""
    embed_state_n_to_nplus2(source_basis, source_state, target_basis; ...)

Embed the low-N orbitals into the identical magnetic quantum numbers of the
N+2 sphere (a shift by one orbital, or `nf` configuration bits), then create
two particles with the rotational scalar

    sum_m (-1)^(j-m) c^dagger_{m,a} c^dagger_{-m,b}.

For even source `N_orb`, the orbital pair and the symmetric internal O(5)
metric preserve Lz, both Cartan charges, vector parity, and Ry.  The target
projection is performed directly with `Basis.cfgr/cffac`, without constructing
an unsafe dense configuration-to-state matrix.  The returned vector is ready
for `GetEigensystem(...; initvec=seed)`.

The present scalar-pair construction intentionally rejects odd source
`N_orb`: for integer target angular momentum a J=0 fermion pair needs an
antisymmetric internal channel, whereas the O(5) invariant metric is
symmetric.
"""
function embed_state_n_to_nplus2(source_basis::Basis, source_state::AbstractVector,
                                target_basis::Basis;
                                nf::Int=6,
                                channels=nothing,
                                relative_sign::Number=1,
                                pair_power::Real=2,
                                output_type::Type=FuzzifiED.ElementType,
                                normalize::Bool=true,
                                validate_diagonal::Bool=true,
                                target_secd=nothing,
                                target_qnd=nothing)
    _check_state(source_basis, source_state)
    source_basis.cfs.no % nf == 0 || throw(ArgumentError("source sites are not divisible by nf"))
    target_basis.cfs.no % nf == 0 || throw(ArgumentError("target sites are not divisible by nf"))
    source_nm = source_basis.cfs.no ÷ nf
    target_nm = target_basis.cfs.no ÷ nf
    target_nm == source_nm + 2 || throw(ArgumentError(
        "expected target N_orb = source N_orb + 2, got $source_nm -> $target_nm"))
    output_type in (Float64, ComplexF64) || throw(ArgumentError(
        "output_type must be Float64 or ComplexF64"))
    iseven(source_nm) || throw(ArgumentError(
        "the symmetric J=0 O(5)-singlet pair currently requires even source N_orb"))
    target_basis.cfs.no <= 63 || throw(ArgumentError(
        "FuzzifiED Int64 configurations require nf * target N_orb <= 63"))
    if validate_diagonal
        (target_secd === nothing) == (target_qnd === nothing) || throw(ArgumentError(
            "target_secd and target_qnd must be supplied together"))
    end

    channel_list, occupation_info = if channels === nothing
        occupation_guided_channels(source_basis, source_state;
                                   nf=nf, relative_sign=relative_sign,
                                   pair_power=pair_power)
    else
        converted = PairChannel[PairChannel(Int(c.flavour_a), Int(c.flavour_b),
                                            ComplexF64(c.coefficient)) for c in channels]
        converted, nothing
    end
    isempty(channel_list) && throw(ArgumentError("at least one pair channel is required"))
    for channel in channel_list
        1 <= channel.flavour_a <= nf || throw(ArgumentError("invalid flavour_a"))
        1 <= channel.flavour_b <= nf || throw(ArgumentError("invalid flavour_b"))
        isfinite(channel.coefficient) || throw(ArgumentError("non-finite channel coefficient"))
    end

    source_amplitudes = _source_config_amplitudes(source_basis, source_state)
    seed = zeros(ComplexF64, target_basis.dim)
    attempted = 0
    pauli_blocked = 0
    absent = 0
    diagonal_failures = 0

    for (source_cf, source_amplitude) in source_amplitudes
        # Adding one empty orbital below all old orbitals shifts every old site
        # by nf bits and preserves its physical magnetic quantum number m.
        embedded_cf = source_cf << nf
        for orbital in 1:target_nm
            partner = target_nm + 1 - orbital
            orbital_phase = isodd(target_nm - orbital) ? -1.0 : 1.0
            for channel in channel_list
                attempted += 1
                site_a = (orbital - 1) * nf + channel.flavour_a
                site_b = (partner - 1) * nf + channel.flavour_b
                created = _create_pair(embedded_cf, site_a, site_b)
                if created === nothing
                    pauli_blocked += 1
                    continue
                end
                target_cf, fermion_sign = created
                if validate_diagonal && target_secd !== nothing &&
                   !validate_configuration_sector(target_cf, target_secd, target_qnd)
                    diagonal_failures += 1
                    continue
                end
                id = safe_conf_id(target_basis.cfs, target_cf)
                if id == 0 || target_basis.cfgr[id] < 1
                    absent += 1
                    continue
                end
                group = target_basis.cfgr[id]
                amplitude = source_amplitude * channel.coefficient *
                            orbital_phase * fermion_sign
                seed[group] += conj(target_basis.cffac[id]) * amplitude
            end
        end
    end

    diagonal_failures == 0 || error(
        "$diagonal_failures generated configurations violated the requested diagonal sector")
    projected_norm = norm(seed)
    projected_norm > 0 || error(
        "cross-N pair seed has zero weight in the requested target sector")
    normalize && (seed ./= projected_norm)
    output_seed = if output_type == Float64
        imaginary_norm = norm(imag.(seed))
        imaginary_norm <= 5e-12 * max(norm(seed), 1.0) || error(
            "cross-N seed is genuinely complex (imaginary norm=$imaginary_norm); use output_type=ComplexF64")
        real.(seed)
    elseif output_type == ComplexF64
        seed
    else
        seed # output_type was checked before the expensive projection loop
    end
    diagnostics = (
        source_nm=source_nm,
        target_nm=target_nm,
        source_basis_dimension=source_basis.dim,
        target_basis_dimension=target_basis.dim,
        source_configuration_count=length(source_amplitudes),
        attempted=attempted,
        pauli_blocked=pauli_blocked,
        absent_from_target_sector=absent,
        projected_norm_before_normalization=projected_norm,
        normalized_norm=norm(output_seed),
        occupation_info=occupation_info,
        channels=channel_list,
    )
    return output_seed, diagnostics
end

end # module
