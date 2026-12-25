#!/usr/bin/env julia

# Parameterised CSV version of the MIT-licensed FuzzifiED.jl
# examples/ising_ope.jl.  The physics formulae reproduce Hu, He and Zhu,
# PRL 131, 031601 (2023); this file adds low-N loops, residual diagnostics,
# reverse-matrix-element checks and machine-readable output.

using FuzzifiED
using LinearAlgebra
using Printf

FuzzifiED.ElementType = Float64

const SIGMA1 = [1.0 0.0; 0.0 0.0]
const SIGMA2 = [0.0 0.0; 0.0 1.0]
const SIGMAX = [0.0 1.0; 1.0 0.0]
const SIGMAZ = [1.0 0.0; 0.0 -1.0]

function parse_cli(args)
    opts = Dict(
        "nms" => "6,8",
        "states" => "24",
        "out" => joinpath(@__DIR__, "results", "ising_low_n_ope.csv"),
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    nms = parse.(Int, filter(!isempty, strip.(split(opts["nms"], ','))))
    all(nm -> nm >= 4, nms) || error("All nms must be at least 4")
    all(nm -> nm <= 8, nms) || error("Local safety limit: all nms must be at most 8")
    all(iseven, nms) || error(
        "This particle-hole-resolved Ising implementation requires even N_orb; use N=4,6,8"
    )
    return (
        nms=nms,
        nstates=parse(Int, opts["states"]),
        out=abspath(opts["out"]),
    )
end

near_l2(value, ell; atol=8e-4) = abs(real(value) - ell * (ell + 1)) < atol

function diagonalize_sector(basis, h_terms, l2_terms, nstates)
    hmat = OpMat(Operator(basis, h_terms))
    energies, states = if basis.dim <= nstates + 2
        # The N=4 odd block is only four dimensional.  Asking ARPACK for
        # dim-2 states would discard sigma', so solve tiny blocks exactly.
        decomposition = eigen(Hermitian(Matrix(hmat)))
        decomposition.values, decomposition.vectors
    else
        count = min(nstates, basis.dim - 2)
        GetEigensystem(hmat, count)
    end
    l2mat = OpMat(Operator(basis, l2_terms))
    l2 = [real(states[:, i]' * l2mat * states[:, i]) for i in eachindex(energies)]
    residuals = [norm(hmat * states[:, i] - energies[i] * states[:, i]) for i in eachindex(energies)]
    return (energies=real.(energies), states=states, l2=l2, residuals=residuals)
end

function pick(data, ell; index=1, label="state")
    candidates = [i for i in eachindex(data.energies) if near_l2(data.l2[i], ell)]
    length(candidates) >= index || error(
        "Missing $label: need ell=$ell index=$index, found $(length(candidates)); increase --states"
    )
    i = candidates[index]
    return (state=data.states[:, i], energy=data.energies[i], residual=data.residuals[i], index=i)
end

function pick_optional(data, ell; index=1)
    candidates = [i for i in eachindex(data.energies) if near_l2(data.l2[i], ell)]
    length(candidates) >= index || return nothing
    i = candidates[index]
    return (state=data.states[:, i], energy=data.energies[i], residual=data.residuals[i], index=i)
end

function rephase_to_positive(selected, overlap)
    isnothing(selected) && return nothing
    abs(overlap) > 1e-14 || return selected
    phase = overlap / abs(overlap)
    return merge(selected, (state=phase * selected.state,))
end

function terms_relative_error(left, right)
    left_dict = Dict(Tuple(term.cstr) => term.coeff for term in SimplifyTerms(left))
    right_dict = Dict(Tuple(term.cstr) => term.coeff for term in SimplifyTerms(right))
    keys_all = union(keys(left_dict), keys(right_dict))
    numerator = sqrt(sum(abs2(get(left_dict, key, 0.0) - get(right_dict, key, 0.0)) for key in keys_all))
    denominator = sqrt(sum(abs2(get(right_dict, key, 0.0)) for key in keys_all))
    return numerator / max(denominator, eps())
end

function local_epsilon_observable(nm, nf=2)
    up = GetDensityObs(nm, nf, SIGMA1)
    down = GetDensityObs(nm, nf, SIGMA2)
    transverse = GetDensityObs(nm, nf, SIGMAX)
    coefficient_v0 = 4π * (2nm - 1) / nm^2
    coefficient_v1 = 4π * (2nm - 3) / nm^2
    density_pair = (up * down + down * up) / 2
    laplacian_pair = (
        up * Laplacian(down) + down * Laplacian(up)
    ) / 2
    interaction = (
        (2 * 4.75 * coefficient_v0 + 2 * coefficient_v1) * density_pair +
        (2 * coefficient_v1 * 2 / (nm - 1)) * laplacian_pair
    )
    return interaction + 3.16 * transverse
end

function measure_ising(nm; nstates=24)
    nf = 2
    qnd = [GetNeQNDiag(2 * nm), GetLz2QNDiag(nm, nf)]
    qnf = [
        GetParityQNOffd(nm, nf, [2, 1], [1, -1]),
        GetFlavPermQNOffd(nm, nf, [2, 1]),
        GetRotyQNOffd(nm, nf),
    ]
    h_terms = SimplifyTerms(
        GetDenIntTerms(nm, nf, 2 .* [4.75, 1.0], SIGMA1, SIGMA2) -
        3.16 * GetPolTerms(nm, nf, SIGMAX)
    )
    l2_terms = GetL2Terms(nm, nf)
    cfs = Confs(2 * nm, [nm, 0], qnd)
    basis_even = Basis(cfs, [1, 1, 1], qnf)
    basis_odd = Basis(cfs, [1, -1, 1], qnf)

    even = diagonalize_sector(basis_even, h_terms, l2_terms, nstates)
    odd = diagonalize_sector(basis_odd, h_terms, l2_terms, nstates)

    vacuum = pick(even, 0; index=1, label="vacuum")
    epsilon = pick(even, 0; index=2, label="epsilon")
    stress = pick(even, 2; index=1, label="stress tensor")
    epsilon_prime = pick_optional(even, 0; index=4)
    sigma = pick(odd, 0; index=1, label="sigma")
    sigma_spin2 = pick_optional(odd, 2; index=2)
    sigma_prime = pick_optional(odd, 0; index=4)

    obs_nz = GetDensityObs(nm, nf, SIGMAZ)
    obs_nx = GetDensityObs(nm, nf, SIGMAX)
    nz00_terms = SimplifyTerms(GetComponent(obs_nz, 0.0, 0.0))
    nz20_terms = SimplifyTerms(GetComponent(obs_nz, 2.0, 0.0))
    nx00_terms = SimplifyTerms(GetComponent(obs_nx, 0.0, 0.0))
    nx20_terms = SimplifyTerms(GetComponent(obs_nx, 2.0, 0.0))
    epsilon_global_terms = SimplifyTerms(
        GetDenIntTerms(nm, nf, 2 .* [4.75, 1.0], SIGMA1, SIGMA2) +
        3.16 * GetPolTerms(nm, nf, SIGMAX)
    )
    epsilon_observable = local_epsilon_observable(nm, nf)
    epsilon_terms = SimplifyTerms(sqrt(4π) * GetComponent(epsilon_observable, 0.0, 0.0))
    epsilon20_terms = SimplifyTerms(sqrt(4π) * GetComponent(epsilon_observable, 2.0, 0.0))
    epsilon_l0_identity_error = terms_relative_error(epsilon_terms, epsilon_global_terms)
    epsilon_l0_identity_error < 1e-11 || error(
        "Local O_epsilon integral does not match the pseudopotential Hamiltonian: relative error=$epsilon_l0_identity_error"
    )

    nz00 = Operator(basis_even, basis_odd, nz00_terms; red_q=1)
    nz20 = Operator(basis_even, basis_odd, nz20_terms; red_q=1)
    nz00_back = Operator(basis_odd, basis_even, nz00_terms; red_q=1)
    nz20_back = Operator(basis_odd, basis_even, nz20_terms; red_q=1)
    nx00_even = Operator(basis_even, basis_even, nx00_terms; red_q=1)
    nx00_odd = Operator(basis_odd, basis_odd, nx00_terms; red_q=1)
    nx20_even = Operator(basis_even, basis_even, nx20_terms; red_q=1)
    nx20_odd = Operator(basis_odd, basis_odd, nx20_terms; red_q=1)
    epsilon_even = Operator(basis_even, basis_even, epsilon_terms; red_q=1)
    epsilon_odd = Operator(basis_odd, basis_odd, epsilon_terms; red_q=1)
    epsilon20_even = Operator(basis_even, basis_even, epsilon20_terms; red_q=1)

    # Fix a reproducible Table-I-compatible real phase convention before
    # reporting signed ratios: D_sigma>0, f_sigma_sigma_epsilon>0,
    # f_sigma_sigma_T>0, then positive reference OPEs orient epsilon', sigma',
    # and sigma_spin2 respectively.  The microscopic O_epsilon overlap itself
    # is allowed to be negative in this convention.
    sigma = rephase_to_positive(sigma, sigma.state' * nz00 * vacuum.state)
    epsilon = rephase_to_positive(epsilon, sigma.state' * nz00 * epsilon.state)
    stress = rephase_to_positive(stress, sigma.state' * nz20 * stress.state)
    if !isnothing(epsilon_prime)
        epsilon_prime = rephase_to_positive(
            epsilon_prime, sigma.state' * nz00 * epsilon_prime.state
        )
    end
    if !isnothing(sigma_prime)
        sigma_prime = rephase_to_positive(
            sigma_prime, sigma_prime.state' * nz00 * epsilon.state
        )
    end
    if !isnothing(sigma_spin2)
        sigma_spin2 = rephase_to_positive(
            sigma_spin2, sigma_spin2.state' * nz20 * epsilon.state
        )
    end

    norm_sigma = sigma.state' * nz00 * vacuum.state
    norm_sigma_back = vacuum.state' * nz00_back * sigma.state
    norm_epsilon_x = epsilon.state' * nx00_even * vacuum.state
    vacuum_x = vacuum.state' * nx00_even * vacuum.state
    norm_epsilon_o = epsilon.state' * epsilon_even * vacuum.state
    vacuum_o = vacuum.state' * epsilon_even * vacuum.state

    f_sigma_sigma_epsilon_density = abs(sigma.state' * nz00 * epsilon.state / norm_sigma)
    f_sigma_sigma_epsilon_back = abs(epsilon.state' * nz00_back * sigma.state / norm_sigma_back)
    f_sigma_sigma_epsilon_x = abs((sigma.state' * nx00_odd * sigma.state - vacuum_x) / norm_epsilon_x)
    f_sigma_sigma_epsilon_composite = abs(
        (sigma.state' * epsilon_odd * sigma.state - vacuum_o) / norm_epsilon_o
    )
    f_epsilon_epsilon_epsilon_x = abs(
        (epsilon.state' * nx00_even * epsilon.state - vacuum_x) / norm_epsilon_x
    )
    f_epsilon_epsilon_epsilon_composite = abs(
        (epsilon.state' * nx00_even * epsilon.state - vacuum_o) / norm_epsilon_o
    )
    # The upstream FuzzifiED example uses nx00_even in the preceding numerator
    # while dividing by the O_epsilon overlap.  Keep that legacy value for an
    # exact regression, but also compute the operator-consistent numerator.
    f_epsilon_epsilon_epsilon_composite_corrected = abs(
        (epsilon.state' * epsilon_even * epsilon.state - vacuum_o) / norm_epsilon_o
    )
    f_sigma_sigma_epsilon_prime = isnothing(epsilon_prime) ? NaN : abs(
        sigma.state' * nz00 * epsilon_prime.state / norm_sigma
    )
    f_epsilon_epsilon_epsilon_prime_x = isnothing(epsilon_prime) ? NaN : abs(
        epsilon.state' * nx00_even * epsilon_prime.state / norm_epsilon_x
    )
    f_epsilon_epsilon_epsilon_prime_composite = isnothing(epsilon_prime) ? NaN : abs(
        epsilon.state' * epsilon_even * epsilon_prime.state / norm_epsilon_o
    )
    f_sigma_prime_sigma_epsilon_density = isnothing(sigma_prime) ? NaN : abs(
        sigma_prime.state' * nz00 * epsilon.state / norm_sigma
    )
    f_sigma_prime_sigma_epsilon_x = isnothing(sigma_prime) ? NaN : abs(
        sigma_prime.state' * nx00_odd * sigma.state / norm_epsilon_x
    )
    f_sigma_prime_sigma_epsilon_prime = (
        isnothing(sigma_prime) || isnothing(epsilon_prime)
    ) ? NaN : abs(
        sigma_prime.state' * nz00 * epsilon_prime.state / norm_sigma
    )
    f_sigma_prime_epsilon_sigma_prime_x = isnothing(sigma_prime) ? NaN : abs(
        (sigma_prime.state' * nx00_odd * sigma_prime.state - vacuum_x) / norm_epsilon_x
    )
    f_sigma_prime_epsilon_sigma_prime_composite = isnothing(sigma_prime) ? NaN : abs(
        (sigma_prime.state' * epsilon_odd * sigma_prime.state - vacuum_o) / norm_epsilon_o
    )
    f_sigma_sigma_stress = abs(sigma.state' * nz20 * stress.state / norm_sigma) * sqrt(15 / 8)
    f_sigma_prime_sigma_stress = isnothing(sigma_prime) ? NaN : abs(
        sigma_prime.state' * nz20 * stress.state / norm_sigma
    ) * sqrt(15 / 8)
    f_sigma_spin2_epsilon_prime = (
        isnothing(sigma_spin2) || isnothing(epsilon_prime)
    ) ? NaN : abs(
        sigma_spin2.state' * nz20 * epsilon_prime.state / norm_sigma
    ) * sqrt(15 / 8)
    f_sigma_spin2_epsilon = isnothing(sigma_spin2) ? NaN : abs(
        sigma_spin2.state' * nz20 * epsilon.state / norm_sigma
    ) * sqrt(15 / 8)
    f_epsilon_epsilon_stress_x = abs(
        epsilon.state' * nx20_even * stress.state / norm_epsilon_x
    ) * sqrt(15 / 8)
    f_epsilon_epsilon_stress_composite = abs(
        epsilon.state' * epsilon20_even * stress.state / norm_epsilon_o
    ) * sqrt(15 / 8)
    f_stress_stress_epsilon_x = abs(
        (stress.state' * nx00_even * stress.state - vacuum_x) / norm_epsilon_x
    )
    f_stress_stress_epsilon_composite = abs(
        (stress.state' * epsilon_even * stress.state - vacuum_o) / norm_epsilon_o
    )

    signed_f_sigma_sigma_epsilon = real(sigma.state' * nz00 * epsilon.state / norm_sigma)
    signed_f_epsilon_epsilon_epsilon = real(
        (epsilon.state' * epsilon_even * epsilon.state - vacuum_o) / norm_epsilon_o
    )
    signed_f_sigma_sigma_epsilon_prime = isnothing(epsilon_prime) ? NaN : real(
        sigma.state' * nz00 * epsilon_prime.state / norm_sigma
    )
    signed_f_epsilon_epsilon_epsilon_prime = isnothing(epsilon_prime) ? NaN : real(
        epsilon.state' * epsilon_even * epsilon_prime.state / norm_epsilon_o
    )
    signed_f_sigma_prime_sigma_epsilon = isnothing(sigma_prime) ? NaN : real(
        sigma_prime.state' * nz00 * epsilon.state / norm_sigma
    )
    signed_f_sigma_prime_sigma_epsilon_prime = (
        isnothing(sigma_prime) || isnothing(epsilon_prime)
    ) ? NaN : real(sigma_prime.state' * nz00 * epsilon_prime.state / norm_sigma)
    signed_f_sigma_prime_epsilon_sigma_prime = isnothing(sigma_prime) ? NaN : real(
        (sigma_prime.state' * epsilon_odd * sigma_prime.state - vacuum_o) / norm_epsilon_o
    )
    signed_f_sigma_sigma_stress = real(
        sigma.state' * nz20 * stress.state / norm_sigma
    ) * sqrt(15 / 8)
    signed_f_sigma_prime_sigma_stress = isnothing(sigma_prime) ? NaN : real(
        sigma_prime.state' * nz20 * stress.state / norm_sigma
    ) * sqrt(15 / 8)
    signed_f_epsilon_epsilon_stress_x = real(
        epsilon.state' * nx20_even * stress.state / norm_epsilon_x
    ) * sqrt(15 / 8)
    signed_f_epsilon_epsilon_stress_composite = real(
        epsilon.state' * epsilon20_even * stress.state / norm_epsilon_o
    ) * sqrt(15 / 8)
    signed_f_stress_epsilon_stress = real(
        (stress.state' * epsilon_even * stress.state - vacuum_o) / norm_epsilon_o
    )
    signed_f_sigma_epsilon_sigma_spin2 = isnothing(sigma_spin2) ? NaN : real(
        sigma_spin2.state' * nz20 * epsilon.state / norm_sigma
    ) * sqrt(15 / 8)
    signed_f_sigma_epsilon_prime_sigma_spin2 = (
        isnothing(sigma_spin2) || isnothing(epsilon_prime)
    ) ? NaN : real(
        sigma_spin2.state' * nz20 * epsilon_prime.state / norm_sigma
    ) * sqrt(15 / 8)

    scalar_conjugacy_error = max(
        abs(norm_sigma - conj(norm_sigma_back)),
        abs(
            sigma.state' * nz00 * epsilon.state -
            conj(epsilon.state' * nz00_back * sigma.state)
        ),
    )
    spin2_conjugacy_values = Float64[
        abs(
            sigma.state' * nz20 * stress.state -
            conj(stress.state' * nz20_back * sigma.state)
        ),
    ]
    if !isnothing(sigma_prime)
        push!(spin2_conjugacy_values, abs(
            sigma_prime.state' * nz20 * stress.state -
            conj(stress.state' * nz20_back * sigma_prime.state)
        ))
    end
    if !isnothing(sigma_spin2)
        push!(spin2_conjugacy_values, abs(
            sigma_spin2.state' * nz20 * epsilon.state -
            conj(epsilon.state' * nz20_back * sigma_spin2.state)
        ))
        if !isnothing(epsilon_prime)
            push!(spin2_conjugacy_values, abs(
                sigma_spin2.state' * nz20 * epsilon_prime.state -
                conj(epsilon_prime.state' * nz20_back * sigma_spin2.state)
            ))
        end
    end
    spin2_conjugacy_error = maximum(spin2_conjugacy_values)

    scale = (stress.energy - vacuum.energy) / 3
    dimension(state) = isnothing(state) ? NaN : (state.energy - vacuum.energy) / scale
    state_index(state) = isnothing(state) ? -1 : state.index
    return (
        nm=nm,
        basis_even_dim=basis_even.dim,
        basis_odd_dim=basis_odd.dim,
        delta_sigma=(sigma.energy - vacuum.energy) / scale,
        delta_epsilon=(epsilon.energy - vacuum.energy) / scale,
        delta_stress=(stress.energy - vacuum.energy) / scale,
        delta_epsilon_prime=dimension(epsilon_prime),
        delta_sigma_prime=dimension(sigma_prime),
        delta_sigma_spin2=dimension(sigma_spin2),
        epsilon_prime_state_index=state_index(epsilon_prime),
        sigma_prime_state_index=state_index(sigma_prime),
        sigma_spin2_state_index=state_index(sigma_spin2),
        f_sigma_sigma_epsilon_density=f_sigma_sigma_epsilon_density,
        f_sigma_sigma_epsilon_back=f_sigma_sigma_epsilon_back,
        f_sigma_sigma_epsilon_x=f_sigma_sigma_epsilon_x,
        f_sigma_sigma_epsilon_composite=f_sigma_sigma_epsilon_composite,
        f_epsilon_epsilon_epsilon_x=f_epsilon_epsilon_epsilon_x,
        f_epsilon_epsilon_epsilon_composite=f_epsilon_epsilon_epsilon_composite,
        f_epsilon_epsilon_epsilon_composite_corrected=f_epsilon_epsilon_epsilon_composite_corrected,
        f_sigma_sigma_epsilon_prime=f_sigma_sigma_epsilon_prime,
        f_epsilon_epsilon_epsilon_prime_x=f_epsilon_epsilon_epsilon_prime_x,
        f_epsilon_epsilon_epsilon_prime_composite=f_epsilon_epsilon_epsilon_prime_composite,
        f_sigma_prime_sigma_epsilon_density=f_sigma_prime_sigma_epsilon_density,
        f_sigma_prime_sigma_epsilon_x=f_sigma_prime_sigma_epsilon_x,
        f_sigma_prime_sigma_epsilon_prime=f_sigma_prime_sigma_epsilon_prime,
        f_sigma_prime_epsilon_sigma_prime_x=f_sigma_prime_epsilon_sigma_prime_x,
        f_sigma_prime_epsilon_sigma_prime_composite=f_sigma_prime_epsilon_sigma_prime_composite,
        f_sigma_sigma_stress=f_sigma_sigma_stress,
        f_sigma_prime_sigma_stress=f_sigma_prime_sigma_stress,
        f_epsilon_epsilon_stress_x=f_epsilon_epsilon_stress_x,
        f_epsilon_epsilon_stress_composite=f_epsilon_epsilon_stress_composite,
        f_sigma_spin2_epsilon=f_sigma_spin2_epsilon,
        f_sigma_spin2_epsilon_prime=f_sigma_spin2_epsilon_prime,
        has_sigma_prime=!isnothing(sigma_prime),
        has_second_sigma_spin2=!isnothing(sigma_spin2),
        has_epsilon_prime=!isnothing(epsilon_prime),
        f_stress_stress_epsilon_x=f_stress_stress_epsilon_x,
        f_stress_stress_epsilon_composite=f_stress_stress_epsilon_composite,
        signed_f_sigma_sigma_epsilon=signed_f_sigma_sigma_epsilon,
        signed_f_epsilon_epsilon_epsilon=signed_f_epsilon_epsilon_epsilon,
        signed_f_sigma_sigma_epsilon_prime=signed_f_sigma_sigma_epsilon_prime,
        signed_f_epsilon_epsilon_epsilon_prime=signed_f_epsilon_epsilon_epsilon_prime,
        signed_f_sigma_prime_sigma_epsilon=signed_f_sigma_prime_sigma_epsilon,
        signed_f_sigma_prime_sigma_epsilon_prime=signed_f_sigma_prime_sigma_epsilon_prime,
        signed_f_sigma_prime_epsilon_sigma_prime=signed_f_sigma_prime_epsilon_sigma_prime,
        signed_f_sigma_sigma_stress=signed_f_sigma_sigma_stress,
        signed_f_sigma_prime_sigma_stress=signed_f_sigma_prime_sigma_stress,
        signed_f_epsilon_epsilon_stress_x=signed_f_epsilon_epsilon_stress_x,
        signed_f_epsilon_epsilon_stress_composite=signed_f_epsilon_epsilon_stress_composite,
        signed_f_stress_epsilon_stress=signed_f_stress_epsilon_stress,
        signed_f_sigma_epsilon_sigma_spin2=signed_f_sigma_epsilon_sigma_spin2,
        signed_f_sigma_epsilon_prime_sigma_spin2=signed_f_sigma_epsilon_prime_sigma_spin2,
        normalization_sigma=abs(norm_sigma),
        normalization_epsilon_x=abs(norm_epsilon_x),
        normalization_epsilon_composite=abs(norm_epsilon_o),
        epsilon_l0_identity_error=epsilon_l0_identity_error,
        scalar_conjugacy_error=scalar_conjugacy_error,
        spin2_conjugacy_error=spin2_conjugacy_error,
        conjugacy_error=max(scalar_conjugacy_error, spin2_conjugacy_error),
        max_h_residual=maximum(vcat(even.residuals, odd.residuals)),
    )
end

function write_csv(path, rows)
    mkpath(dirname(path))
    names = propertynames(first(rows))
    open(path, "w") do io
        println(io, join(names, ','))
        for row in rows
            println(io, join((getproperty(row, name) for name in names), ','))
        end
    end
end

function main(args=ARGS)
    opt = parse_cli(args)
    rows = NamedTuple[]
    for nm in opt.nms
        @printf("Ising low-N OPE check: N_orb=%d\n", nm)
        row = measure_ising(nm; nstates=opt.nstates)
        push!(rows, row)
        @printf(
            "  Delta_sigma=%.6f Delta_epsilon=%.6f f_sse=%.6f residual=%.3e\n",
            row.delta_sigma,
            row.delta_epsilon,
            row.f_sigma_sigma_epsilon_density,
            row.max_h_residual,
        )
    end
    write_csv(opt.out, rows)
    println("wrote $(opt.out)")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
