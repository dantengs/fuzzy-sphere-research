#!/usr/bin/env julia

# Low-energy O(5) adaptation of the conformal-generator improvement introduced
# by Fardelli, Fitzpatrick, and Katz, arXiv:2409.02998 and arXiv:2602.04958.
#
# This script deliberately keeps the Hamiltonian fixed.  It optimizes the
# microscopic l=1 operator Lambda_z = P_z + K_z, constructs 3 K_z^dagger K_z
# in scalar sectors, projects low-lying primaries, and recomputes scalar OPE
# ratios.  Therefore it tests state/OPE improvement, not spectrum improvement.

include(joinpath(@__DIR__, "o5_vector_scan.jl"))
include(joinpath(@__DIR__, "o5_fitzpatrick_hotstart.jl"))

const DEFAULT_U1 = 0.197
const DEFAULT_H1 = -0.0985

function parse_generator_cli(args)
    opts = Dict{String,String}(
        "nms" => "4,5,6,7",
        "u1" => string(DEFAULT_U1),
        "h1" => string(DEFAULT_H1),
        "nstates" => "24",
        "target-nstates" => "48",
        "anchor-nstates" => "64",
        "k2-threshold" => "0.25",
        "eig-tol" => "1e-8",
        "ncv" => "0",
        "num-th" => "0",
        "checkpoint-dir" => "",
        "resume" => "false",
        "save-seed" => "none",
        "seed-noise" => "1e-6",
        "outdir" => joinpath(@__DIR__, "results_fitzpatrick"),
    )
    positional = String[]
    for arg in args
        if startswith(arg, "--")
            pair = split(arg[3:end], '='; limit=2)
            length(pair) == 2 || error("Use --name=value syntax: $arg")
            haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
            opts[pair[1]] = pair[2]
        else
            push!(positional, arg)
        end
    end
    nms = isempty(positional) ? parse.(Int, split(opts["nms"], ',')) :
        parse.(Int, positional)
    function parse_bool(name)
        value = lowercase(strip(opts[name]))
        value in ("true", "1", "yes") && return true
        value in ("false", "0", "no") && return false
        error("--$name must be true or false")
    end
    checkpoint_text = strip(opts["checkpoint-dir"])
    checkpoint_dir = isempty(checkpoint_text) ? nothing : abspath(checkpoint_text)
    resume = parse_bool("resume")
    save_seed = Symbol(lowercase(strip(opts["save-seed"])))
    save_seed in (:none, :ground) || error("--save-seed must be none or ground")
    resume && checkpoint_dir === nothing &&
        error("--resume=true needs --checkpoint-dir=PATH")
    save_seed != :none && checkpoint_dir === nothing &&
        error("--save-seed=$save_seed needs --checkpoint-dir=PATH")
    num_th = parse(Int, opts["num-th"])
    num_th == 0 && (num_th = FuzzifiED.NumThreads)
    return (
        nms=nms,
        u1=parse(Float64, opts["u1"]),
        h1=parse(Float64, opts["h1"]),
        nstates=parse(Int, opts["nstates"]),
        target_nstates=parse(Int, opts["target-nstates"]),
        anchor_nstates=parse(Int, opts["anchor-nstates"]),
        k2_threshold=parse(Float64, opts["k2-threshold"]),
        eig_tol=parse(Float64, opts["eig-tol"]),
        ncv=parse(Int, opts["ncv"]),
        num_th=num_th,
        checkpoint_dir=checkpoint_dir,
        resume=resume,
        save_seed=save_seed,
        seed_noise=parse(Float64, opts["seed-noise"]),
        outdir=abspath(opts["outdir"]),
    )
end

function find_sector(workspace, q1, q2, parity, ry)
    matches = filter(workspace.sectors) do sector
        sector.q1 == q1 && sector.q2 == q2 &&
        sector.parity == parity && sector.ry == ry
    end
    length(matches) == 1 || error(
        "Expected one sector for (q1,q2,parity,ry)=($q1,$q2,$parity,$ry)",
    )
    return only(matches)
end

function diagonalize_sector(
    workspace, sector, h_terms, point;
    nstates=24, eig_tol=1e-8, ncv=0,
    num_th=FuzzifiED.NumThreads, checkpoint_dir=nothing,
    resume=false, save_seed=:none, seed_noise=1e-6,
)
    sector_started = time_ns()
    count = min(nstates, sector.basis.dim - 2)
    count >= 2 || error("Sector is too small")
    operator_started = time_ns()
    hmat = OpMat(
        Operator(sector.basis, h_terms); num_th=num_th, disp_std=false,
    )
    operator_seconds = (time_ns() - operator_started) / 1e9

    seed_file = checkpoint_dir === nothing ? nothing :
        fitz_seed_path(checkpoint_dir, workspace, sector)
    loaded = if resume && seed_file !== nothing
        load_fitz_ground_seed(seed_file, workspace, sector, sector.basis)
    else
        (state=nothing, bytes=0, seconds=0.0, source_point=nothing)
    end
    initvec = loaded.state
    warm_started = initvec !== nothing
    warm_started && count > 1 && seed_noise == 0 && error(
        "seed_noise must be positive for a multi-state warm start",
    )
    warm_started && prepare_fitz_solver_seed!(
        initvec, workspace, sector, point, seed_noise,
    )

    eigensolve_started = time_ns()
    energies, states = safe_fitz_get_eigensystem(
        hmat, count;
        tol=eig_tol, ncv=ncv,
        initvec=warm_started ? initvec : Float64[],
        num_th=num_th, disp_std=false,
    )
    eigensolve_seconds = (time_ns() - eigensolve_started) / 1e9

    label_started = time_ns()
    max_h_residual = 0.0
    levels = NamedTuple[]
    for i in eachindex(energies)
        state = states[:, i]
        isfinite(energies[i]) || error("ARPACK returned a non-finite eigenvalue")
        all(isfinite, state) || error("ARPACK returned a non-finite eigenvector")
        state_norm = norm(state)
        isfinite(state_norm) && state_norm > 0 ||
            error("ARPACK returned a zero or non-finite eigenvector")
        hstate = hmat * state
        l2state = sector.l2mat * state
        c2state = sector.c2mat * state
        l2 = real(state' * l2state)
        c2 = real(state' * c2state)
        h_residual = norm(hstate - real(energies[i]) * state) /
            max(norm(hstate), abs(real(energies[i])), 1.0)
        max_h_residual = max(max_h_residual, h_residual)
        push!(levels, (
            energy=real(energies[i]), state=state,
            ell=spin_from_l2(l2), l2=l2, c2=c2,
            h_residual=h_residual,
            l2_residual=norm(l2state - l2 * state),
            c2_residual=norm(c2state - c2 * state),
        ))
    end
    label_seconds = (time_ns() - label_started) / 1e9
    residual_limit = max(100 * Float64(eig_tol), 1e-9)
    max_h_residual <= residual_limit || error(
        "ARPACK residual $max_h_residual exceeds acceptance limit $residual_limit",
    )
    # Only a finite, normalized, residual-checked ground state may replace the
    # previous cache generation.
    saved = if save_seed == :ground && seed_file !== nothing
        write_fitz_ground_seed(
            seed_file, workspace, sector, point, sector.basis, states[:, 1],
        )
    else
        (bytes=0, seconds=0.0)
    end
    diagnostics = (
        tag=fitz_sector_tag(sector),
        basis_dimension=sector.basis.dim,
        state_count=count,
        warm_started=warm_started,
        operator_seconds=operator_seconds,
        eigensolve_seconds=eigensolve_seconds,
        label_seconds=label_seconds,
        seed_read_seconds=loaded.seconds,
        seed_write_seconds=saved.seconds,
        seed_read_bytes=loaded.bytes,
        seed_write_bytes=saved.bytes,
        max_h_residual=max_h_residual,
        total_seconds=(time_ns() - sector_started) / 1e9,
    )
    @printf(
        "  sector %s: dim=%d states=%d warm_start=%s eigensolve=%.3fs max_H_residual=%.3e\n",
        diagnostics.tag, diagnostics.basis_dimension, diagnostics.state_count,
        warm_started ? "yes" : "no", eigensolve_seconds, max_h_residual,
    )
    return levels, diagnostics
end

function pick(labels, ell, c2; index=1)
    selected = filter(labels) do row
        row.ell == ell && near(row.c2, c2; atol=8e-4)
    end
    length(selected) >= index || error(
        "Missing state ell=$ell C2=$c2 index=$index; found $(length(selected))",
    )
    return selected[index]
end

function pick_nearest_scaled_dimension(
    labels, ell, c2, vacuum_energy, alpha, target_delta;
    exclude=nothing, allow_missing=false,
)
    selected = filter(labels) do row
        row.ell == ell && near(row.c2, c2; atol=8e-4) && row !== exclude
    end
    if isempty(selected)
        allow_missing && return nothing, NaN
        error("Missing state ell=$ell C2=$c2")
    end
    distances = [abs(alpha * (row.energy - vacuum_energy) - target_delta)
                 for row in selected]
    return selected[argmin(distances)], minimum(distances)
end

function o5_local_observables(nm)
    nf = 6
    mat_u = Matrix{ComplexF64}(I, nf, nf)
    for i in (1, 3)
        mat_u[i:(i + 1), i:(i + 1)] = [
            1 / sqrt(2)  1 / sqrt(2)
            im / sqrt(2) -im / sqrt(2)
        ]
    end
    mat_0 = mat_one(nf, nf, nf)
    mat_v = [
        mat_u' * (mat_one(nf, i, nf) + mat_one(nf, nf, i)) * mat_u
        for i in 1:(nf - 1)
    ]
    obs_ne = GetDensityObs(nm, nf)
    obs_v = GetDensityObs.(nm, nf, mat_v)
    lap_v = Laplacian.(obs_v)
    obs_0 = GetDensityObs(nm, nf, mat_0)
    return (
        density=StoreComps(obs_ne' * obs_ne),
        # The l=0 integral is Hermitian after integration by parts, but its
        # l=1 density need not be.  Symmetrize before extracting Lambda_z.
        gradient=StoreComps((obs_v' * lap_v + lap_v' * obs_v) / 2),
        field=StoreComps(obs_0),
    )
end

function generator_candidates(local_obs)
    return [
        SimplifyTerms(GetComponent(local_obs.density, 1.0, 0.0)),
        SimplifyTerms(GetComponent(local_obs.gradient, 1.0, 0.0)),
        SimplifyTerms(GetComponent(local_obs.field, 1.0, 0.0)),
    ]
end

function raw_generator_terms(local_obs, u1, h1)
    density = local_obs.density - u1 * local_obs.gradient + h1 * local_obs.field
    return SimplifyTerms(GetComponent(density, 1.0, 0.0))
end

function phase_fixed_real_row(values)
    pivot = argmax(abs.(values))
    abs(values[pivot]) > 1e-14 || return zeros(length(values)), 0.0
    phased = values .* exp(-im * angle(values[pivot]))
    imaginary_fraction = norm(imag.(phased)) / max(norm(phased), eps())
    return real.(phased), imaginary_fraction
end

function fit_generator_terms(
    candidates, source_sector, target_sector, vacuum, singlet,
    dsinglet, d3singlet, delta_s,
)
    operators = [
        Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
        for terms in candidates
    ]

    # Fitzpatrick-style low-energy conditions.  Lambda annihilates the vacuum
    # in the two lowest singlet descendant channels and has the CFT-normalized
    # matrix element between S and partial S.  Each row has an arbitrary state
    # phase; fix it before solving for real coefficients of Hermitian densities.
    leak_s_complex = [dsinglet.state' * op * vacuum.state for op in operators]
    calibration_complex = [dsinglet.state' * op * singlet.state for op in operators]
    leak_s, imag_s = phase_fixed_real_row(leak_s_complex)
    calibration, imag_cal = phase_fixed_real_row(calibration_complex)
    if isnothing(d3singlet)
        constraints = vcat(leak_s', calibration')
        target = [0.0, sqrt(2 * delta_s)]
        imag_s3 = 0.0
    else
        leak_s3_complex = [d3singlet.state' * op * vacuum.state for op in operators]
        leak_s3, imag_s3 = phase_fixed_real_row(leak_s3_complex)
        constraints = vcat(leak_s', leak_s3', calibration')
        target = [0.0, 0.0, sqrt(2 * delta_s)]
    end

    column_scale = [max(norm(constraints[:, i]), eps()) for i in axes(constraints, 2)]
    scaled_constraints = constraints * Diagonal(1 ./ column_scale)
    singular = svd(scaled_constraints)
    scale_c = maximum(singular.S)
    tol = max(size(constraints)...) * eps(Float64) * max(scale_c, eps())
    effective_rank = count(value -> value > tol, singular.S)
    scaled_coeff = pinv(scaled_constraints; rtol=tol / max(scale_c, eps())) * target
    coeff = scaled_coeff ./ column_scale
    residual = constraints * coeff - target
    terms = SimplifyTerms(coeff' * candidates)
    condition_nonzero = effective_rank == 0 ? Inf :
        singular.S[1] / singular.S[effective_rank]
    accepted = size(constraints, 1) >= length(candidates) &&
        effective_rank == length(candidates) &&
        norm(residual) <= 1e-8 * max(norm(target), 1.0) &&
        max(imag_s, imag_s3, imag_cal) <= 1e-8
    diagnostics = (
        effective_rank=effective_rank,
        condition_nonzero=condition_nonzero,
        coefficient_norm=norm(scaled_coeff),
        constraint_count=size(constraints, 1),
        residual=residual,
        residual_norm=norm(residual),
        max_imaginary_fraction=max(imag_s, imag_s3, imag_cal),
        accepted=accepted,
    )
    return terms, singular.S, coeff, constraints, diagnostics
end

function normalize_generator_terms(
    terms, source_sector, target_sector, singlet, dsinglet, delta_s,
)
    op = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    matrix_element = dsinglet.state' * op * singlet.state
    abs(matrix_element) > 1e-12 || error("Generator normalization matrix element vanished")
    # The overall phase is immaterial for K^dagger K.  Keeping the complex
    # quotient also makes the calibrated matrix element positive and real.
    scale = sqrt(2 * delta_s) / matrix_element
    return SimplifyTerms(scale * terms)
end

function action_metrics(
    terms, source_sector, target_sector, primary, descendant, delta_primary,
)
    op = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    image = op * primary.state
    norm2 = max(real(image' * image), 0.0)
    amplitude = descendant.state' * image
    fidelity = norm2 > 0 ? clamp(abs2(amplitude) / norm2, 0.0, 1.0) : 0.0
    target = sqrt(2 * delta_primary)
    return (
        norm2=norm2,
        amplitude=abs(amplitude),
        amplitude_relative_error=abs(abs(amplitude) - target) / target,
        fidelity=fidelity,
        leakage=1 - fidelity,
    )
end

function vacuum_leakage(terms, source_sector, target_sector, vacuum)
    op = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    image = op * vacuum.state
    return max(real(image' * image), 0.0)
end

function generator_conjugacy_error(
    terms, source_sector, target_sector, source_levels, target_levels; ncheck=6,
)
    forward = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    backward = Operator(target_sector.basis, source_sector.basis, terms; red_q=1)
    sources = source_levels[1:min(ncheck, length(source_levels))]
    targets = target_levels[1:min(ncheck, length(target_levels))]
    fmat = Matrix{ComplexF64}(undef, length(targets), length(sources))
    bdag = similar(fmat)
    for i in eachindex(targets), j in eachindex(sources)
        fmat[i, j] = targets[i].state' * forward * sources[j].state
        bdag[i, j] = conj(sources[j].state' * backward * targets[i].state)
    end
    overlap = sum(conj.(bdag) .* fmat)
    phase = abs(overlap) > 1e-14 ? overlap / abs(overlap) : one(overlap)
    return norm(fmat - phase * bdag) / max(norm(fmat), norm(bdag), eps())
end

function scalar_k_projection(
    terms, source_sector, target_sector, source_levels, target_levels,
    c2, nstates_out; k2_threshold=0.25, reference_descendant=nothing,
)
    target_ceiling = maximum(row.energy for row in target_levels)
    scalars_all = filter(
        row -> row.ell == 0 && near(row.c2, c2; atol=8e-4), source_levels,
    )
    # A scalar is trusted only if the computed target list extends above it;
    # then every lower-energy l=1 state in that sector is included.
    scalars = filter(row -> row.energy < target_ceiling - 1e-8, scalars_all)
    vectors = filter(row -> row.ell == 1 && near(row.c2, c2; atol=8e-4), target_levels)
    length(scalars) >= nstates_out || error(
        "Need $nstates_out scalar states in C2=$c2, found $(length(scalars))",
    )
    !isempty(vectors) || error("No spin-one states in C2=$c2")

    op = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    lambda = Matrix{ComplexF64}(undef, length(vectors), length(scalars))
    for i in eachindex(vectors), j in eachindex(scalars)
        element = vectors[i].state' * op * scalars[j].state
        # K lowers the radial energy; the complementary entries define P=K^dagger.
        lambda[i, j] = vectors[i].energy < scalars[j].energy - 1e-10 ? element : 0
    end
    # Between scalar states rotational invariance gives sum_A K_A^dagger K_A
    # = 3 K_z^dagger K_z.
    k2 = Hermitian(3 * lambda' * lambda)
    lambda_singular_values = svdvals(lambda)
    lambda_scale = isempty(lambda_singular_values) ? 0.0 : lambda_singular_values[1]
    lambda_rank = count(
        value -> value > max(size(lambda)...) * eps(Float64) * max(lambda_scale, eps()),
        lambda_singular_values,
    )
    keig = eigen(k2)
    order = sortperm(real.(keig.values))
    ordered_values = real.(keig.values[order])
    threshold_count = count(value -> value <= k2_threshold, ordered_values)
    keep_count = max(threshold_count, nstates_out)
    keep_count = min(keep_count, length(scalars))
    q = keig.vectors[:, order[1:keep_count]]

    hdiag = Diagonal([row.energy for row in scalars])
    heff = Hermitian(q' * hdiag * q)
    heig = eigen(heff)
    horder = sortperm(real.(heig.values))
    coeffs = q * heig.vectors[:, horder]
    basis_states = hcat((row.state for row in scalars)...)
    projected = [begin
        coeff = coeffs[:, i]
        state = basis_states * coeff
        state /= norm(state)
        energy = real(heig.values[horder[i]])
        energy2 = real(coeff' * (hdiag * hdiag) * coeff)
        (
            energy=energy,
            energy_variance=max(energy2 - energy^2, 0.0),
            state=state,
            k2=real(coeff' * k2 * coeff),
        )
    end for i in 1:keep_count]
    discarded_index = keep_count < length(scalars) ? keep_count + 1 : nothing
    if isnothing(discarded_index)
        discarded_energy = NaN
        discarded_variance = NaN
        discarded_reference_fidelity = NaN
        discarded_mixing = ""
    else
        discarded_coeff = keig.vectors[:, order[discarded_index]]
        discarded_energy = real(discarded_coeff' * hdiag * discarded_coeff)
        discarded_energy2 = real(discarded_coeff' * (hdiag * hdiag) * discarded_coeff)
        discarded_variance = max(discarded_energy2 - discarded_energy^2, 0.0)
        discarded_mixing = join(abs2.(discarded_coeff), ';')
        image_coeff = lambda * discarded_coeff
        image_norm2 = real(image_coeff' * image_coeff)
        if isnothing(reference_descendant) || image_norm2 <= eps()
            discarded_reference_fidelity = NaN
        else
            discarded_state = hcat((row.state for row in scalars)...) * discarded_coeff
            reference_amplitude = reference_descendant.state' * (op * discarded_state)
            discarded_reference_fidelity = clamp(
                abs2(reference_amplitude) / image_norm2, 0.0, 1.0,
            )
        end
    end
    primary_invariance_defect = norm(
        (I - q * q') * hdiag * q,
    ) / max(norm(hdiag * q), eps())
    return (
        states=projected,
        k2_eigenvalues=ordered_values,
        scalar_energies=[row.energy for row in scalars],
        projection_dimension=keep_count,
        threshold_dimension=threshold_count,
        projection_accepted=threshold_count >= nstates_out,
        k2_kept_max=ordered_values[keep_count],
        k2_discarded_min=keep_count < length(ordered_values) ?
            ordered_values[keep_count + 1] : Inf,
        scalar_count=length(scalars),
        scalar_count_unfiltered=length(scalars_all),
        vector_count=length(vectors),
        lambda_rank=lambda_rank,
        lambda_singular_values=lambda_singular_values,
        target_ceiling=target_ceiling,
        closure_margin=target_ceiling - maximum(row.energy for row in scalars),
        primary_invariance_defect=primary_invariance_defect,
        discarded_energy=discarded_energy,
        discarded_energy_variance=discarded_variance,
        discarded_reference_fidelity=discarded_reference_fidelity,
        discarded_mixing=discarded_mixing,
    )
end

function raising_vector_terms_local(nm)
    nf = 6
    mat_vplus = zeros(nf, nf)
    mat_vplus[1, nf] = 1.0
    mat_vplus[nf, 2] = 1.0
    return SimplifyTerms(GetComponent(GetDensityObs(nm, nf, mat_vplus), 0.0, 0.0))
end

function ope_ratios(
    nm, sec_00, sec_10, sec_20, vacuum, singlet, phi, tensor2,
)
    vector_terms = raising_vector_terms_local(nm)
    op_00_to_10 = Operator(sec_00.basis, sec_10.basis, vector_terms; red_q=1)
    op_10_to_20 = Operator(sec_10.basis, sec_20.basis, vector_terms; red_q=1)
    normalization = phi.state' * op_00_to_10 * vacuum.state
    abs(normalization) > 1e-12 || error("OPE normalization vanished")
    lambda_s = abs(phi.state' * op_00_to_10 * singlet.state / normalization)
    lambda_t2_projector = abs(
        tensor2.state' * op_10_to_20 * phi.state / normalization,
    )
    return (
        lambda_s=lambda_s,
        lambda_t2_projector=lambda_t2_projector,
        lambda_t2_bootstrap=lambda_t2_projector / sqrt(2),
    )
end


function singlet_ope_ratio(nm, sec_00, sec_10, vacuum, singlet, phi)
    vector_terms = raising_vector_terms_local(nm)
    op_00_to_10 = Operator(sec_00.basis, sec_10.basis, vector_terms; red_q=1)
    normalization = phi.state' * op_00_to_10 * vacuum.state
    abs(normalization) > 1e-12 || error("OPE normalization vanished")
    return abs(phi.state' * op_00_to_10 * singlet.state / normalization)
end

function overlap2(state1, state2)
    return abs2(state1' * state2) / real((state1' * state1) * (state2' * state2))
end

function compute_size(
    nm; u1=DEFAULT_U1, h1=DEFAULT_H1, nstates=24,
    target_nstates=48, anchor_nstates=64, k2_threshold=0.25,
    eig_tol=1e-8, ncv=0, num_th=FuzzifiED.NumThreads,
    checkpoint_dir=nothing, resume=false, save_seed=:none,
    seed_noise=1e-6,
)
    run_started = time_ns()
    eig_tol > 0 || error("eig_tol must be positive")
    ncv >= 0 || error("ncv must be non-negative")
    num_th >= 1 || error("num_th must be positive")
    seed_noise >= 0 || error("seed_noise must be non-negative")
    save_seed in (:none, :ground) || error("save_seed must be :none or :ground")
    resume && checkpoint_dir === nothing &&
        error("resume=true needs a checkpoint_dir")
    save_seed != :none && checkpoint_dir === nothing &&
        error("save_seed=$save_seed needs a checkpoint_dir")
    checkpoint_dir !== nothing && mkpath(checkpoint_dir)
    FuzzifiED.NumThreads = num_th
    @printf("Fitzpatrick O(5): building N_orb=%d ...\n", nm)
    workspace_started = time_ns()
    workspace = build_workspace(
        nm; sector_mode=:highest,
        highest_weights=((0, 0, 0), (1, 0, 1), (2, 0, 0)),
    )
    workspace_seconds = (time_ns() - workspace_started) / 1e9
    h_terms = SimplifyTerms(
        workspace.density_terms - u1 * workspace.gradient_terms + h1 * workspace.field_terms,
    )

    sec_00_p = find_sector(workspace, 0, 0, 0, 1)
    sec_00_m = find_sector(workspace, 0, 0, 0, -1)
    sec_10_p = find_sector(workspace, 1, 0, 1, 1)
    sec_10_m = find_sector(workspace, 1, 0, 1, -1)
    sec_20_p = find_sector(workspace, 2, 0, 0, 1)
    sec_20_m = find_sector(workspace, 2, 0, 0, -1)

    point = (u1=Float64(u1), h1=Float64(h1))
    common_diag = (
        eig_tol=eig_tol, ncv=ncv, num_th=num_th,
        checkpoint_dir=checkpoint_dir, resume=resume,
        save_seed=save_seed, seed_noise=seed_noise,
    )
    lev_00_p, diag_00_p = diagonalize_sector(
        workspace, sec_00_p, h_terms, point; nstates, common_diag...,
    )
    lev_00_m, diag_00_m = diagonalize_sector(
        workspace, sec_00_m, h_terms, point;
        nstates=anchor_nstates, common_diag...,
    )
    lev_10_p, diag_10_p = diagonalize_sector(
        workspace, sec_10_p, h_terms, point; nstates, common_diag...,
    )
    lev_10_m, diag_10_m = diagonalize_sector(
        workspace, sec_10_m, h_terms, point;
        nstates=target_nstates, common_diag...,
    )
    lev_20_p, diag_20_p = diagonalize_sector(
        workspace, sec_20_p, h_terms, point; nstates, common_diag...,
    )
    lev_20_m, diag_20_m = diagonalize_sector(
        workspace, sec_20_m, h_terms, point;
        nstates=target_nstates, common_diag...,
    )
    diagonalization_diagnostics = (
        diag_00_p, diag_00_m, diag_10_p, diag_10_m, diag_20_p, diag_20_m,
    )

    vacuum = pick(lev_00_p, 0, 0; index=1)
    singlet = pick(lev_00_p, 0, 0; index=2)
    stress = pick(lev_00_p, 2, 0; index=1)
    phi = pick(lev_10_p, 0, 2; index=1)
    dphi = pick(lev_10_m, 1, 2; index=1)
    tensor2 = pick(lev_20_p, 0, 5; index=1)
    dtensor2 = pick(lev_20_m, 1, 5; index=1)

    alpha_t = 3 / (stress.energy - vacuum.energy)
    delta_s = alpha_t * (singlet.energy - vacuum.energy)
    delta_phi = alpha_t * (phi.energy - vacuum.energy)
    delta_t2 = alpha_t * (tensor2.energy - vacuum.energy)
    dsinglet, dsinglet_mismatch = pick_nearest_scaled_dimension(
        lev_00_m, 1, 0, vacuum.energy, alpha_t, delta_s + 1,
    )
    d3singlet, d3singlet_mismatch = pick_nearest_scaled_dimension(
        lev_00_m, 1, 0, vacuum.energy, alpha_t, delta_s + 3;
        exclude=dsinglet, allow_missing=true,
    )
    l1_singlets = sort(
        filter(state -> state.ell == 1 && near(state.c2, 0.0; atol=8e-4), lev_00_m);
        by=state -> state.energy,
    )
    l1_singlet_dimensions = [
        alpha_t * (state.energy - vacuum.energy) for state in l1_singlets
    ]
    d3_target = delta_s + 3
    d3_bracketed = any(value -> value < d3_target, l1_singlet_dimensions) &&
        any(value -> value > d3_target, l1_singlet_dimensions)

    local_obs = o5_local_observables(nm)
    candidates = generator_candidates(local_obs)
    improved_terms, constraint_singular_values, coeff, constraints, fit_diag =
        fit_generator_terms(
        candidates, sec_00_p, sec_00_m, vacuum, singlet,
        dsinglet, d3singlet, delta_s,
    )
    fit_accepted = fit_diag.accepted && !isnothing(d3singlet) && d3_bracketed
    fit_accepted || @warn(
        "Generator anchors are incomplete or rank deficient; improved columns are diagnostic only",
        nm, constraint_count=fit_diag.constraint_count,
        constraint_rank=fit_diag.effective_rank, d3_bracketed,
    )
    raw_terms = raw_generator_terms(local_obs, u1, h1)
    raw_terms = normalize_generator_terms(
        raw_terms, sec_00_p, sec_00_m, singlet, dsinglet, delta_s,
    )

    raw_s = action_metrics(
        raw_terms, sec_00_p, sec_00_m, singlet, dsinglet, delta_s,
    )
    imp_s = action_metrics(
        improved_terms, sec_00_p, sec_00_m, singlet, dsinglet, delta_s,
    )
    raw_phi = action_metrics(
        raw_terms, sec_10_p, sec_10_m, phi, dphi, delta_phi,
    )
    imp_phi = action_metrics(
        improved_terms, sec_10_p, sec_10_m, phi, dphi, delta_phi,
    )
    raw_t2 = action_metrics(
        raw_terms, sec_20_p, sec_20_m, tensor2, dtensor2, delta_t2,
    )
    imp_t2 = action_metrics(
        improved_terms, sec_20_p, sec_20_m, tensor2, dtensor2, delta_t2,
    )

    proj_singlet = scalar_k_projection(
        improved_terms, sec_00_p, sec_00_m, lev_00_p, lev_00_m, 0.0, 2;
        k2_threshold, reference_descendant=dsinglet,
    )
    proj_vector = scalar_k_projection(
        improved_terms, sec_10_p, sec_10_m, lev_10_p, lev_10_m, 2.0, 1;
        k2_threshold,
    )
    proj_tensor2 = scalar_k_projection(
        improved_terms, sec_20_p, sec_20_m, lev_20_p, lev_20_m, 5.0, 1;
        k2_threshold,
    )

    vacuum_k = proj_singlet.states[1]
    singlet_k = proj_singlet.states[2]
    phi_k = proj_vector.states[1]
    tensor2_k = proj_tensor2.states[1]
    raw_ope = ope_ratios(nm, sec_00_p, sec_10_p, sec_20_p,
        vacuum, singlet, phi, tensor2)
    improved_ope = ope_ratios(nm, sec_00_p, sec_10_p, sec_20_p,
        vacuum_k, singlet_k, phi_k, tensor2_k)

    raw_singlet_scalars = filter(
        state -> state.ell == 0 && near(state.c2, 0.0; atol=8e-4), lev_00_p,
    )
    raw_sprime = length(raw_singlet_scalars) >= 3 ? raw_singlet_scalars[3] : nothing
    raw_sprime_partner = length(raw_singlet_scalars) >= 4 ?
        raw_singlet_scalars[4] : nothing
    projected_sprime = length(proj_singlet.states) >= 3 ?
        proj_singlet.states[3] : nothing
    lambda_sprime_raw = isnothing(raw_sprime) ? NaN : singlet_ope_ratio(
        nm, sec_00_p, sec_10_p, vacuum, raw_sprime, phi,
    )
    lambda_sprime_partner_raw = isnothing(raw_sprime_partner) ? NaN :
        singlet_ope_ratio(
            nm, sec_00_p, sec_10_p, vacuum, raw_sprime_partner, phi,
        )
    lambda_sprime_k = isnothing(projected_sprime) ? NaN : singlet_ope_ratio(
        nm, sec_00_p, sec_10_p, vacuum_k, projected_sprime, phi_k,
    )

    conjugacy_raw = generator_conjugacy_error(
        raw_terms, sec_00_p, sec_00_m, lev_00_p, lev_00_m,
    )
    conjugacy_improved = generator_conjugacy_error(
        improved_terms, sec_00_p, sec_00_m, lev_00_p, lev_00_m,
    )

    compute_seconds = (time_ns() - run_started) / 1e9
    warm_start_sector_count = count(diag -> diag.warm_started, diagonalization_diagnostics)
    eigensolve_seconds_total = sum(
        diag.eigensolve_seconds for diag in diagonalization_diagnostics
    )
    diagonalization_seconds_total = sum(
        diag.total_seconds for diag in diagonalization_diagnostics
    )
    max_h_residual = maximum(
        diag.max_h_residual for diag in diagonalization_diagnostics
    )
    row = (
        nm=nm, u1=u1, h1=h1, nstates=nstates,
        target_nstates=target_nstates, anchor_nstates=anchor_nstates,
        k2_threshold=k2_threshold,
        alpha_stress=alpha_t,
        delta_phi_stress=delta_phi,
        delta_s_stress=delta_s,
        delta_t2_stress=delta_t2,
        constraint_sv_max=constraint_singular_values[1],
        constraint_sv_second=length(constraint_singular_values) >= 2 ?
            constraint_singular_values[2] : NaN,
        constraint_sv_min=length(constraint_singular_values) >= 3 ?
            constraint_singular_values[3] : NaN,
        coeff_density=real(coeff[1]),
        coeff_gradient=real(coeff[2]),
        coeff_field=real(coeff[3]),
        constraint_rank=fit_diag.effective_rank,
        constraint_condition=fit_diag.condition_nonzero,
        constraint_residual=fit_diag.residual_norm,
        constraint_imaginary_fraction=fit_diag.max_imaginary_fraction,
        coefficient_norm=fit_diag.coefficient_norm,
        constraint_count=fit_diag.constraint_count,
        generator_fit_accepted=fit_accepted,
        constraint_leak_s_density=constraints[1, 1],
        constraint_leak_s3_density=fit_diag.constraint_count == 3 ?
            constraints[2, 1] : NaN,
        constraint_calibration_density=constraints[end, 1],
        residual_vac_dsinglet=fit_diag.residual[1],
        residual_vac_d3singlet=fit_diag.constraint_count == 3 ?
            fit_diag.residual[2] : NaN,
        residual_s_normalization=fit_diag.residual[end],
        dsinglet_dimension_mismatch=dsinglet_mismatch,
        d3singlet_dimension_mismatch=d3singlet_mismatch,
        d3singlet_bracketed=d3_bracketed,
        l1_singlet_count=length(l1_singlets),
        l1_singlet_dimensions=join(l1_singlet_dimensions, ';'),
        generator_conjugacy_error_raw=conjugacy_raw,
        generator_conjugacy_error_improved=conjugacy_improved,
        vacuum_leakage_raw=vacuum_leakage(raw_terms, sec_00_p, sec_00_m, vacuum),
        vacuum_leakage_improved=vacuum_leakage(
            improved_terms, sec_00_p, sec_00_m, vacuum,
        ),
        fidelity_s_raw=raw_s.fidelity,
        fidelity_s_improved=imp_s.fidelity,
        fidelity_phi_raw=raw_phi.fidelity,
        fidelity_phi_improved=imp_phi.fidelity,
        fidelity_t2_raw=raw_t2.fidelity,
        fidelity_t2_improved=imp_t2.fidelity,
        amp_error_phi_raw=raw_phi.amplitude_relative_error,
        amp_error_phi_improved=imp_phi.amplitude_relative_error,
        amp_error_t2_raw=raw_t2.amplitude_relative_error,
        amp_error_t2_improved=imp_t2.amplitude_relative_error,
        lambda_s_raw=raw_ope.lambda_s,
        lambda_s_k=improved_ope.lambda_s,
        lambda_t2_raw=raw_ope.lambda_t2_bootstrap,
        lambda_t2_k=improved_ope.lambda_t2_bootstrap,
        lambda_sprime_raw_candidate=lambda_sprime_raw,
        lambda_sprime_raw_partner=lambda_sprime_partner_raw,
        lambda_sprime_raw_subspace_norm=
            isfinite(lambda_sprime_raw) && isfinite(lambda_sprime_partner_raw) ?
            hypot(lambda_sprime_raw, lambda_sprime_partner_raw) : NaN,
        lambda_sprime_k_candidate=lambda_sprime_k,
        delta_sprime_raw_candidate=isnothing(raw_sprime) ? NaN :
            alpha_t * (raw_sprime.energy - vacuum.energy),
        delta_sprime_raw_partner=isnothing(raw_sprime_partner) ? NaN :
            alpha_t * (raw_sprime_partner.energy - vacuum.energy),
        delta_sprime_k_candidate=isnothing(projected_sprime) ? NaN :
            alpha_t * (projected_sprime.energy - vacuum.energy),
        k2_sprime_candidate=isnothing(projected_sprime) ? NaN : projected_sprime.k2,
        energy_variance_sprime_candidate=isnothing(projected_sprime) ? NaN :
            projected_sprime.energy_variance,
        overlap_vacuum=overlap2(vacuum.state, vacuum_k.state),
        overlap_s=overlap2(singlet.state, singlet_k.state),
        overlap_phi=overlap2(phi.state, phi_k.state),
        overlap_t2=overlap2(tensor2.state, tensor2_k.state),
        k2_vacuum=vacuum_k.k2,
        k2_s=singlet_k.k2,
        k2_phi=phi_k.k2,
        k2_t2=tensor2_k.k2,
        energy_variance_vacuum=vacuum_k.energy_variance,
        energy_variance_s=singlet_k.energy_variance,
        energy_variance_phi=phi_k.energy_variance,
        energy_variance_t2=tensor2_k.energy_variance,
        projection_dim_singlet=proj_singlet.projection_dimension,
        projection_dim_vector=proj_vector.projection_dimension,
        projection_dim_t2=proj_tensor2.projection_dimension,
        threshold_dim_singlet=proj_singlet.threshold_dimension,
        threshold_dim_vector=proj_vector.threshold_dimension,
        threshold_dim_t2=proj_tensor2.threshold_dimension,
        projection_accepted_singlet=proj_singlet.projection_accepted,
        projection_accepted_vector=proj_vector.projection_accepted,
        projection_accepted_t2=proj_tensor2.projection_accepted,
        k2_gap_singlet=proj_singlet.k2_discarded_min - proj_singlet.k2_kept_max,
        k2_gap_vector=proj_vector.k2_discarded_min - proj_vector.k2_kept_max,
        k2_gap_t2=proj_tensor2.k2_discarded_min - proj_tensor2.k2_kept_max,
        k2_discarded_singlet=proj_singlet.k2_discarded_min,
        k2_discarded_vector=proj_vector.k2_discarded_min,
        k2_discarded_t2=proj_tensor2.k2_discarded_min,
        singlet_scalar_count=proj_singlet.scalar_count,
        vector_scalar_count=proj_vector.scalar_count,
        tensor2_scalar_count=proj_tensor2.scalar_count,
        singlet_scalar_count_unfiltered=proj_singlet.scalar_count_unfiltered,
        vector_scalar_count_unfiltered=proj_vector.scalar_count_unfiltered,
        tensor2_scalar_count_unfiltered=proj_tensor2.scalar_count_unfiltered,
        closure_margin_singlet=proj_singlet.closure_margin,
        closure_margin_vector=proj_vector.closure_margin,
        closure_margin_t2=proj_tensor2.closure_margin,
        lambda_rank_singlet=proj_singlet.lambda_rank,
        lambda_rank_vector=proj_vector.lambda_rank,
        lambda_rank_t2=proj_tensor2.lambda_rank,
        lambda_singular_singlet=join(proj_singlet.lambda_singular_values, ';'),
        primary_invariance_defect_singlet=proj_singlet.primary_invariance_defect,
        descendant_k2_singlet=proj_singlet.k2_discarded_min,
        descendant_delta_singlet=isfinite(proj_singlet.discarded_energy) ?
            alpha_t * (proj_singlet.discarded_energy - vacuum.energy) : NaN,
        descendant_gap_from_s=isfinite(proj_singlet.discarded_energy) ?
            alpha_t * (proj_singlet.discarded_energy - singlet.energy) : NaN,
        descendant_k2_cft_ratio=isfinite(proj_singlet.k2_discarded_min) ?
            proj_singlet.k2_discarded_min / (4 * delta_s - 2) : NaN,
        descendant_energy_variance=proj_singlet.discarded_energy_variance,
        descendant_to_dsinglet_fidelity=proj_singlet.discarded_reference_fidelity,
        descendant_raw_mixing=proj_singlet.discarded_mixing,
        k2_spectrum_singlet=join(proj_singlet.k2_eigenvalues, ';'),
        k2_spectrum_vector=join(proj_vector.k2_eigenvalues, ';'),
        k2_spectrum_t2=join(proj_tensor2.k2_eigenvalues, ';'),
        projected_singlet_energies=join((state.energy for state in proj_singlet.states), ';'),
        projected_singlet_k2=join((state.k2 for state in proj_singlet.states), ';'),
        eig_tol=eig_tol,
        ncv=ncv,
        num_th=num_th,
        resume_requested=resume,
        save_seed=string(save_seed),
        seed_noise=seed_noise,
        warm_start_sector_count=warm_start_sector_count,
        seed_read_bytes_total=sum(
            diag.seed_read_bytes for diag in diagonalization_diagnostics
        ),
        seed_write_bytes_total=sum(
            diag.seed_write_bytes for diag in diagonalization_diagnostics
        ),
        seed_read_seconds_total=sum(
            diag.seed_read_seconds for diag in diagonalization_diagnostics
        ),
        seed_write_seconds_total=sum(
            diag.seed_write_seconds for diag in diagonalization_diagnostics
        ),
        workspace_seconds=workspace_seconds,
        eigensolve_seconds_total=eigensolve_seconds_total,
        diagonalization_seconds_total=diagonalization_seconds_total,
        compute_seconds=compute_seconds,
        max_h_residual=max_h_residual,
        warm_start_00p=diag_00_p.warm_started,
        warm_start_00m=diag_00_m.warm_started,
        warm_start_10p=diag_10_p.warm_started,
        warm_start_10m=diag_10_m.warm_started,
        warm_start_20p=diag_20_p.warm_started,
        warm_start_20m=diag_20_m.warm_started,
        eigensolve_seconds_00p=diag_00_p.eigensolve_seconds,
        eigensolve_seconds_00m=diag_00_m.eigensolve_seconds,
        eigensolve_seconds_10p=diag_10_p.eigensolve_seconds,
        eigensolve_seconds_10m=diag_10_m.eigensolve_seconds,
        eigensolve_seconds_20p=diag_20_p.eigensolve_seconds,
        eigensolve_seconds_20m=diag_20_m.eigensolve_seconds,
    )
    @printf(
        "  leakage(raw->imp)=%.3e -> %.3e; F_phi=%.6f -> %.6f; lambda_S=%.8f -> %.8f\n",
        row.vacuum_leakage_raw, row.vacuum_leakage_improved,
        row.fidelity_phi_raw, row.fidelity_phi_improved,
        row.lambda_s_raw, row.lambda_s_k,
    )
    @printf(
        "  warm sectors=%d/6; eigensolve=%.3fs; total=%.3fs; max_H_residual=%.3e\n",
        warm_start_sector_count, eigensolve_seconds_total, compute_seconds,
        max_h_residual,
    )
    return row
end

function write_rows(path, rows)
    mkpath(dirname(path))
    columns = propertynames(first(rows))
    open(path, "w") do io
        println(io, join(string.(columns), ','))
        for row in rows
            println(io, join((getproperty(row, col) for col in columns), ','))
        end
    end
end

function linear_fit_rms(rows, field)
    x = 1.0 ./ Float64[getproperty(row, :nm) for row in rows]
    y = Float64[getproperty(row, field) for row in rows]
    design = hcat(ones(length(x)), x)
    coeff = design \ y
    residual = y - design * coeff
    return (intercept=coeff[1], slope=coeff[2], rms=sqrt(sum(abs2, residual) / length(y)))
end

function write_fit_summary(path, rows)
    pairs = [
        (:lambda_s_raw, :lambda_s_k),
        (:lambda_t2_raw, :lambda_t2_k),
        (:fidelity_phi_raw, :fidelity_phi_improved),
        (:fidelity_t2_raw, :fidelity_t2_improved),
    ]
    open(path, "w") do io
        println(io, "observable,variant,intercept,slope,rms,rms_ratio_to_raw")
        for (raw_field, imp_field) in pairs
            raw_fit = linear_fit_rms(rows, raw_field)
            imp_fit = linear_fit_rms(rows, imp_field)
            name = replace(string(raw_field), "_raw" => "")
            @printf(io, "%s,raw,%.12g,%.12g,%.12g,1\n",
                name, raw_fit.intercept, raw_fit.slope, raw_fit.rms)
            @printf(io, "%s,improved,%.12g,%.12g,%.12g,%.12g\n",
                name, imp_fit.intercept, imp_fit.slope, imp_fit.rms,
                raw_fit.rms > 0 ? imp_fit.rms / raw_fit.rms : NaN)
        end
    end
end

function main(args=ARGS)
    opt = parse_generator_cli(args)
    rows = NamedTuple[]
    for nm in opt.nms
        push!(rows, compute_size(
            nm; u1=opt.u1, h1=opt.h1, nstates=opt.nstates,
            target_nstates=opt.target_nstates,
            anchor_nstates=opt.anchor_nstates,
            k2_threshold=opt.k2_threshold,
            eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
            checkpoint_dir=opt.checkpoint_dir, resume=opt.resume,
            save_seed=opt.save_seed, seed_noise=opt.seed_noise,
        ))
    end
    data_path = joinpath(opt.outdir, "generator_ope_comparison.csv")
    fit_path = joinpath(opt.outdir, "fit_summary.csv")
    write_rows(data_path, rows)
    accepted_rows = filter(row -> row.generator_fit_accepted, rows)
    length(accepted_rows) >= 3 && write_fit_summary(fit_path, accepted_rows)
    println("comparison: $data_path")
    length(accepted_rows) >= 3 && println("fit summary (accepted sizes only): $fit_path")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
