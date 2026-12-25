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
include(joinpath(@__DIR__, "o5_fitzpatrick_eigencache.jl"))

const DEFAULT_U1 = 0.197
const DEFAULT_H1 = -0.0985

fitz_native_state(state::Vector{T}) where {T<:Union{Float64,ComplexF64}} = state
fitz_native_state(state::AbstractVector{T}) where {T<:Union{Float64,ComplexF64}} =
    Vector{T}(state)


function fitz_process_cpu_seconds()
    if Sys.islinux()
        timespec = Ref{NTuple{2,Int64}}()
        result = ccall(:clock_gettime, Cint,
                       (Cint, Ref{NTuple{2,Int64}}), 2, timespec)
        result == 0 || error("clock_gettime(CLOCK_PROCESS_CPUTIME_ID) failed")
        seconds, nanoseconds = timespec[]
        return Float64(seconds) + Float64(nanoseconds) / 1e9
    end
    return time()
end

function fitz_memory_kib()
    rss = -1
    hwm = -1
    Sys.islinux() || return (rss=rss, hwm=hwm)
    for line in eachline("/proc/self/status")
        match_result = match(r"^(VmRSS|VmHWM):\s+(\d+)\s+kB$", line)
        match_result === nothing && continue
        value = parse(Int, match_result.captures[2])
        match_result.captures[1] == "VmRSS" ? (rss=value) : (hwm=value)
    end
    return (rss=rss, hwm=hwm)
end

fitz_phase_start() = (wall_ns=time_ns(), cpu_seconds=fitz_process_cpu_seconds())

function fitz_phase_end(name, started; allocated_cores=FuzzifiED.NumThreads, detail="")
    wall_seconds = (time_ns() - started.wall_ns) / 1e9
    cpu_seconds = fitz_process_cpu_seconds() - started.cpu_seconds
    effective_cores = wall_seconds > 0 ? cpu_seconds / wall_seconds : 0.0
    memory = fitz_memory_kib()
    @printf(
        "FITZ_PHASE name=%s wall_seconds=%.9f cpu_seconds=%.9f effective_cores=%.6f utilization=%.6f vmrss_kib=%d vmhwm_kib=%d detail=%s\n",
        name, wall_seconds, cpu_seconds, effective_cores,
        effective_cores / max(Int(allocated_cores), 1), memory.rss, memory.hwm,
        isempty(detail) ? "-" : detail,
    )
    flush(stdout)
    return (
        wall_seconds=wall_seconds, cpu_seconds=cpu_seconds,
        effective_cores=effective_cores, vmrss_kib=memory.rss,
        vmhwm_kib=memory.hwm,
    )
end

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
        "scale" => "current",
        "cache-dir" => "",
        "cache-only" => "false",
        "scalar-delta-max" => "4.2",
        "stage" => "point",
        "sector-select" => "all",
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
    scale = Symbol(opts["scale"])
    scale in (:current, :stress) || error("--scale must be current or stress")
    stage = Symbol(opts["stage"])
    stage in (:point, :sectors) || error("--stage must be point or sectors")
    cache_text = strip(opts["cache-dir"])
    cache_dir = isempty(cache_text) ? nothing : abspath(cache_text)
    cache_only = parse_bool("cache-only")
    (cache_only || stage == :sectors) && cache_dir === nothing &&
        error("cache-only and sectors stage require --cache-dir")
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
        scale=scale, cache_dir=cache_dir, cache_only=cache_only,
        scalar_delta_max=parse(Float64, opts["scalar-delta-max"]),
        stage=stage, sector_select=opts["sector-select"],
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
    cache_dir=nothing, cache_only=false,
)
    sector_started = time_ns()
    cache_path = cache_dir === nothing ? nothing : fitz_eigencache_path(
        cache_dir, workspace, sector, point; nstates, eig_tol, ncv,
    )
    if cache_path !== nothing
        cached = load_fitz_eigencache(cache_path, workspace, sector, point;
                                     nstates, eig_tol, ncv)
        if cached !== nothing
            levels, saved_diag = cached
            diag = merge(saved_diag, (
                cache_hit=true, warm_started=false, eigensolve_seconds=0.0,
                total_seconds=(time_ns()-sector_started)/1e9,
                seed_read_seconds=0.0, seed_write_seconds=0.0,
                seed_read_bytes=0, seed_write_bytes=0,
            ))
            @printf("  eigencache HIT %s states=%d\n", fitz_sector_tag(sector), length(levels))
            return levels, diag
        end
    end
    cache_only && error("Missing validated eigencache for $(fitz_sector_tag(sector))")
    count = min(nstates, sector.basis.dim - 2)
    count >= 2 || error("Sector is too small")
    operator_started = fitz_phase_start()
    hmat = OpMat(
        Operator(sector.basis, h_terms); num_th=num_th, disp_std=false,
    )
    operator_metrics = fitz_phase_end("operator", operator_started;
        allocated_cores=num_th, detail=fitz_sector_tag(sector))
    operator_seconds = operator_metrics.wall_seconds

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

    eigensolve_started = fitz_phase_start()
    energies, states = safe_fitz_get_eigensystem(
        hmat, count;
        tol=eig_tol, ncv=ncv,
        initvec=warm_started ? initvec : Float64[],
        num_th=num_th, disp_std=false,
    )
    eigensolve_metrics = fitz_phase_end("eigensolve", eigensolve_started;
        allocated_cores=num_th, detail=fitz_sector_tag(sector))
    eigensolve_seconds = eigensolve_metrics.wall_seconds
    degeneracy_started = fitz_phase_start()
    resolution = fitz_resolve_degenerate_eigenvectors!(energies,states,hmat,workspace,sector;
        eig_tol,num_th)
    degeneracy_metrics = fitz_phase_end("degeneracy", degeneracy_started;
        allocated_cores=num_th, detail=fitz_sector_tag(sector))

    label_started = fitz_phase_start()
    max_h_residual = 0.0
    h_residuals = Float64[]
    state_buffer = Vector{eltype(states)}(undef, size(states, 1))
    for i in eachindex(energies)
        copyto!(state_buffer, @view states[:, i])
        state = state_buffer
        isfinite(energies[i]) || error("ARPACK returned a non-finite eigenvalue")
        all(isfinite, state) || error("ARPACK returned a non-finite eigenvector")
        state_norm = norm(state)
        isfinite(state_norm) && state_norm > 0 ||
            error("ARPACK returned a zero or non-finite eigenvector")
        hstate = hmat * state
        h_residual = norm(hstate - real(energies[i]) * state) /
            max(norm(hstate), abs(real(energies[i])), 1.0)
        max_h_residual = max(max_h_residual, h_residual)
        push!(h_residuals, h_residual)
    end
    hmat = nothing
    GC.gc()
    # Classify with one large observable resident at a time.
    l2mat = sector.l2mat === nothing ? OpMat(Operator(sector.basis, workspace.l2_terms);
        num_th, disp_std=false) : sector.l2mat
    l2_values = Float64[]
    l2_residuals = Float64[]
    for i in eachindex(energies)
        copyto!(state_buffer, @view states[:, i])
        state = state_buffer
        image = l2mat * state
        value = real(dot(state, image))
        push!(l2_values, value)
        push!(l2_residuals, norm(image - value * state))
    end
    l2mat = nothing
    GC.gc()
    c2mat = sector.c2mat === nothing ? OpMat(Operator(sector.basis, workspace.c2_terms);
        num_th, disp_std=false) : sector.c2mat
    levels = NamedTuple[]
    for i in eachindex(energies)
        copyto!(state_buffer, @view states[:, i])
        native_state = state_buffer
        image = c2mat * native_state
        c2 = real(dot(native_state, image))
        state = @view states[:, i]
        push!(levels, (energy=real(energies[i]), state=state,
            ell=spin_from_l2(l2_values[i]), l2=l2_values[i], c2=c2,
            h_residual=h_residuals[i], l2_residual=l2_residuals[i],
            c2_residual=norm(image-c2*native_state)))
    end
    c2mat = nothing
    sort!(levels; by=row -> row.energy)
    label_metrics = fitz_phase_end("labels", label_started;
        allocated_cores=num_th, detail=fitz_sector_tag(sector))
    label_seconds = label_metrics.wall_seconds
    residual_limit = max(100 * Float64(eig_tol), 1e-9)
    max_h_residual <= residual_limit || error(
        "ARPACK residual $max_h_residual exceeds acceptance limit $residual_limit",
    )
    # Only a finite, normalized, residual-checked ground state may replace the
    # previous cache generation.
    saved = if save_seed == :ground && seed_file !== nothing
        write_fitz_ground_seed(
            seed_file, workspace, sector, point, sector.basis, levels[1].state,
        )
    else
        (bytes=0, seconds=0.0)
    end
    diagnostics = (
        tag=fitz_sector_tag(sector),
        basis_dimension=sector.basis.dim,
        state_count=count,
        max_overlap_before=resolution.max_overlap_before,
        max_overlap_after=resolution.max_overlap_after,
        degenerate_clusters_resolved=resolution.clusters_resolved,
        degeneracy_resolution_seconds=resolution.seconds,
        warm_started=warm_started,
        cache_hit=false,
        operator_seconds=operator_seconds,
        operator_cpu_seconds=operator_metrics.cpu_seconds,
        operator_effective_cores=operator_metrics.effective_cores,
        eigensolve_seconds=eigensolve_seconds,
        eigensolve_cpu_seconds=eigensolve_metrics.cpu_seconds,
        eigensolve_effective_cores=eigensolve_metrics.effective_cores,
        label_seconds=label_seconds,
        label_cpu_seconds=label_metrics.cpu_seconds,
        label_effective_cores=label_metrics.effective_cores,
        degeneracy_cpu_seconds=degeneracy_metrics.cpu_seconds,
        degeneracy_effective_cores=degeneracy_metrics.effective_cores,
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
    if cache_path !== nothing
        cache_started = fitz_phase_start()
        write_fitz_eigencache(cache_path, workspace, sector,
            point, levels, diagnostics; nstates, eig_tol, ncv)
        fitz_phase_end("cache_write", cache_started;
            allocated_cores=num_th, detail=fitz_sector_tag(sector))
    end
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
    dsinglet_state = fitz_native_state(dsinglet.state)
    vacuum_state = fitz_native_state(vacuum.state)
    singlet_state = fitz_native_state(singlet.state)
    leak_s_complex = [dsinglet_state' * op * vacuum_state for op in operators]
    calibration_complex = [dsinglet_state' * op * singlet_state for op in operators]
    leak_s, imag_s = phase_fixed_real_row(leak_s_complex)
    calibration, imag_cal = phase_fixed_real_row(calibration_complex)
    if isnothing(d3singlet)
        constraints = vcat(leak_s', calibration')
        target = [0.0, sqrt(2 * delta_s)]
        imag_s3 = 0.0
    else
        d3singlet_state = fitz_native_state(d3singlet.state)
        leak_s3_complex = [d3singlet_state' * op * vacuum_state for op in operators]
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
    matrix_element = fitz_native_state(dsinglet.state)' * op *
        fitz_native_state(singlet.state)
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
    image = op * fitz_native_state(primary.state)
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
    image = op * fitz_native_state(vacuum.state)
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
    for j in eachindex(sources)
        image = forward * fitz_native_state(sources[j].state)
        for i in eachindex(targets)
            fmat[i,j] = dot(targets[i].state,image)
        end
    end
    for i in eachindex(targets)
        image = backward * fitz_native_state(targets[i].state)
        for j in eachindex(sources)
            bdag[i,j] = conj(dot(sources[j].state,image))
        end
    end
    overlap = sum(conj.(bdag) .* fmat)
    phase = abs(overlap) > 1e-14 ? overlap / abs(overlap) : one(overlap)
    return norm(fmat - phase * bdag) / max(norm(fmat), norm(bdag), eps())
end

function scalar_k_projection(
    terms, source_sector, target_sector, source_levels, target_levels,
    c2, nstates_out; k2_threshold=0.25, reference_descendant=nothing,
    vacuum_energy=0.0, alpha=1.0, scalar_delta_max=Inf,
    primary_reference=nothing,
)
    target_ceiling = maximum(row.energy for row in target_levels)
    scalars_all = filter(
        row -> row.ell == 0 && near(row.c2, c2; atol=8e-4), source_levels,
    )
    # A scalar is trusted only if the computed target list extends above it;
    # then every lower-energy l=1 state in that sector is included.
    requested_ceiling = isfinite(scalar_delta_max) ?
        vacuum_energy + scalar_delta_max/alpha : Inf
    requested_scalars = filter(row -> row.energy <= requested_ceiling, scalars_all)
    window_covered = isfinite(requested_ceiling) &&
        maximum(row.energy for row in source_levels) > requested_ceiling + 1e-8 &&
        target_ceiling > requested_ceiling + 1e-8
    scalars = filter(row -> row.energy < target_ceiling - 1e-8, requested_scalars)
    vectors = filter(row -> row.ell == 1 && near(row.c2, c2; atol=8e-4), target_levels)
    length(scalars) >= nstates_out || error(
        "Need $nstates_out scalar states in C2=$c2, found $(length(scalars))",
    )
    !isempty(vectors) || error("No spin-one states in C2=$c2")

    op = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    lambda = Matrix{ComplexF64}(undef, length(vectors), length(scalars))
    for j in eachindex(scalars)
        image = op * fitz_native_state(scalars[j].state)
        for i in eachindex(vectors)
        element = dot(vectors[i].state, image)
        # K lowers the radial energy; the complementary entries define P=K^dagger.
        lambda[i, j] = vectors[i].energy < scalars[j].energy - 1e-10 ? element : 0
        end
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
    threshold_count >= nstates_out || error(
        "Small-K projection rejected in C2=$c2: only $threshold_count modes below threshold, need $nstates_out. Cached eigensystems remain reusable.",
    )
    keep_count = threshold_count
    q = keig.vectors[:, order[1:keep_count]]

    hdiag = Diagonal([row.energy-vacuum_energy for row in scalars])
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
        energy=energy+vacuum_energy,
            energy_variance=max(energy2 - energy^2, 0.0),
            state=state,
            k2=real(coeff' * k2 * coeff),
            coefficients=coeff,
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
        discarded_shifted_energy = real(discarded_coeff' * hdiag * discarded_coeff)
        discarded_energy = discarded_shifted_energy + vacuum_energy
        discarded_energy2 = real(discarded_coeff' * (hdiag * hdiag) * discarded_coeff)
        discarded_variance = max(discarded_energy2 - discarded_shifted_energy^2, 0.0)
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
    # Raising the verified first descendant and restricting to spin zero gives
    # the candidate level-two descendant direction, including near-null d²phi.
    raised = zeros(ComplexF64, length(scalars))
    if reference_descendant !== nothing
        target_index = findfirst(row -> row === reference_descendant, vectors)
        target_index !== nothing && (raised .= conj.(lambda[target_index, :]))
    end
    raised_norm2 = real(dot(raised, raised))
    classifications = [begin
        fidelity = raised_norm2 > 1e-20 ? abs2(dot(raised, state.coefficients))/raised_norm2 : NaN
        gap = primary_reference === nothing ? NaN : alpha*(state.energy-primary_reference.energy)
        identity = if reference_descendant !== nothing && isfinite(fidelity) &&
                      fidelity >= 0.8 && isfinite(gap) && abs(gap-2) <= 0.6
            "level2_descendant_candidate"
        elseif primary_reference !== nothing && overlap2(state.state, primary_reference.state) > 0.99
            "lowest_primary_candidate"
        elseif isfinite(fidelity) && fidelity > 0.2
            "mixed_unresolved"
        else
            "small_k_candidate"
        end
        (identity=identity, level2_fidelity=fidelity, gap_from_primary=gap)
    end for state in projected]
    return (
        states=projected,
        classifications=classifications,
        scalar_states=scalars,
        target_vectors=vectors,
        lowering_matrix=lambda,
        primary_projector=q*q',
        k2_eigenvalues=ordered_values,
        scalar_energies=[row.energy for row in scalars],
        projection_dimension=keep_count,
        threshold_dimension=threshold_count,
        projection_accepted=threshold_count >= nstates_out && keep_count < length(scalars) &&
            ordered_values[keep_count+1]-ordered_values[keep_count] > 1e-8,
        window_covered=window_covered,
        requested_ceiling=requested_ceiling,
        omitted_requested_scalars=length(requested_scalars)-length(scalars),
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
    phi_state = fitz_native_state(phi.state)
    vacuum_state = fitz_native_state(vacuum.state)
    singlet_state = fitz_native_state(singlet.state)
    tensor2_state = fitz_native_state(tensor2.state)
    normalization = phi_state' * op_00_to_10 * vacuum_state
    abs(normalization) > 1e-12 || error("OPE normalization vanished")
    lambda_s = abs(phi_state' * op_00_to_10 * singlet_state / normalization)
    lambda_t2_projector = abs(
        tensor2_state' * op_10_to_20 * phi_state / normalization,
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
    phi_state = fitz_native_state(phi.state)
    normalization = phi_state' * op_00_to_10 * fitz_native_state(vacuum.state)
    abs(normalization) > 1e-12 || error("OPE normalization vanished")
    return abs(phi_state' * op_00_to_10 * fitz_native_state(singlet.state) /
        normalization)
end

function overlap2(state1, state2)
    return abs2(state1' * state2) / real((state1' * state1) * (state2' * state2))
end

function compute_size(
    nm; u1=DEFAULT_U1, h1=DEFAULT_H1, nstates=24,
    target_nstates=48, anchor_nstates=64, k2_threshold=0.25,
    eig_tol=1e-8, ncv=0, num_th=FuzzifiED.NumThreads,
    checkpoint_dir=nothing, resume=false, save_seed=:none,
    seed_noise=1e-6, scale=:stress, cache_dir=nothing, cache_only=false,
    scalar_delta_max=Inf, artifact_dir=nothing,
)
    run_started = time_ns()
    eig_tol > 0 || error("eig_tol must be positive")
    ncv >= 0 || error("ncv must be non-negative")
    num_th >= 1 || error("num_th must be positive")
    seed_noise >= 0 || error("seed_noise must be non-negative")
    scale in (:stress, :current) || error("scale must be stress or current")
    scalar_delta_max > 0 || error("scalar_delta_max must be positive")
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
        materialize_observables=false,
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
        cache_dir=cache_dir, cache_only=cache_only,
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
    diagonalization_diagnostics = NamedTuple[
        diag_00_p, diag_00_m, diag_10_p, diag_10_m, diag_20_p, diag_20_m,
    ]

    vacuum = pick(lev_00_p, 0, 0; index=1)
    singlet = pick(lev_00_p, 0, 0; index=2)
    stress = pick(lev_00_p, 2, 0; index=1)
    phi = pick(lev_10_p, 0, 2; index=1)
    dphi = pick(lev_10_m, 1, 2; index=1)
    tensor2 = pick(lev_20_p, 0, 5; index=1)
    dtensor2 = pick(lev_20_m, 1, 5; index=1)

    alpha_t = 3 / (stress.energy - vacuum.energy)
    alpha_j = NaN
    current = nothing
    if scale == :current
        current_workspace = build_workspace(nm; sector_mode=:highest,
            highest_weights=((1,1,0),), materialize_observables=false)
        current_sector = find_sector(current_workspace,1,1,0,-1)
        current_levels, current_diag = diagonalize_sector(current_workspace,
            current_sector, h_terms, point; nstates=min(nstates,24), common_diag...)
        current = pick(current_levels,1,3)
        current.energy > vacuum.energy || error("Current gap must be positive")
        alpha_j = 2/(current.energy-vacuum.energy)
        push!(diagonalization_diagnostics,current_diag)
        # Only the current energy/labels are needed by the generator.
        current = merge(current,(state=Float64[],))
        current_levels = nothing
        current_workspace = nothing
        current_sector = nothing
        GC.gc()
    end
    alpha = scale == :current ? alpha_j : alpha_t
    delta_s = alpha * (singlet.energy - vacuum.energy)
    delta_phi = alpha * (phi.energy - vacuum.energy)
    delta_t2 = alpha * (tensor2.energy - vacuum.energy)
    dsinglet, dsinglet_mismatch = pick_nearest_scaled_dimension(
        lev_00_m, 1, 0, vacuum.energy, alpha, delta_s + 1,
    )
    d3singlet, d3singlet_mismatch = pick_nearest_scaled_dimension(
        lev_00_m, 1, 0, vacuum.energy, alpha, delta_s + 3;
        exclude=dsinglet, allow_missing=true,
    )
    l1_singlets = sort(
        filter(state -> state.ell == 1 && near(state.c2, 0.0; atol=8e-4), lev_00_m);
        by=state -> state.energy,
    )
    l1_singlet_dimensions = [
        alpha * (state.energy - vacuum.energy) for state in l1_singlets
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
    fit_accepted = fit_diag.accepted && !isnothing(d3singlet) && d3_bracketed &&
        fit_diag.condition_nonzero < 1e8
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
        k2_threshold, reference_descendant=dsinglet, primary_reference=singlet,
        vacuum_energy=vacuum.energy, alpha, scalar_delta_max,
    )
    proj_vector = scalar_k_projection(
        improved_terms, sec_10_p, sec_10_m, lev_10_p, lev_10_m, 2.0, 1;
        k2_threshold, reference_descendant=dphi, primary_reference=phi,
        vacuum_energy=vacuum.energy, alpha, scalar_delta_max,
    )
    proj_tensor2 = scalar_k_projection(
        improved_terms, sec_20_p, sec_20_m, lev_20_p, lev_20_m, 5.0, 1;
        k2_threshold, reference_descendant=dtensor2, primary_reference=tensor2,
        vacuum_energy=vacuum.energy, alpha, scalar_delta_max,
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
    projections = (singlet=proj_singlet, vector=proj_vector, t2=proj_tensor2)
    rejection_reasons = String[]
    fit_accepted || push!(rejection_reasons,"generator_fit")
    for (name, projection) in pairs(projections)
        projection.projection_accepted || push!(rejection_reasons,"projection_$(name)")
        projection.window_covered || push!(rejection_reasons,"window_$(name)")
    end
    (conjugacy_improved <= 1e-8 && isfinite(conjugacy_improved)) ||
        push!(rejection_reasons,"generator_conjugacy")
    all_levels = (lev_00_p,lev_00_m,lev_10_p,lev_10_m,lev_20_p,lev_20_m)
    max_l2_residual = maximum(row.l2_residual for levels in all_levels for row in levels)
    max_c2_residual = maximum(row.c2_residual for levels in all_levels for row in levels)
    labels_accepted = all(row.ell >= 0 && row.l2_residual < 1e-4 && row.c2_residual < 1e-4
        for levels in all_levels for row in levels)
    if current !== nothing
        max_l2_residual = max(max_l2_residual,current.l2_residual)
        max_c2_residual = max(max_c2_residual,current.c2_residual)
        labels_accepted &= current.ell == 1 && near(current.c2,3.0;atol=8e-4) &&
            current.l2_residual < 1e-4 && current.c2_residual < 1e-4
    end
    labels_accepted || push!(rejection_reasons,"quantum_labels")
    row = (
        nm=nm, u1=u1, h1=h1, nstates=nstates,
        model="ordinary-o5-six-flavor-nu1",
        hamiltonian="density-u1*gradient+h1*field",
        sector_convention="highest-weight-C2vector2",
        julia_version=string(VERSION),fuzzified_version=string(Base.pkgversion(FuzzifiED)),
        generator_source_sha256=_fitz_ec_filehash(@__FILE__),
        manifest_sha256=_fitz_ec_filehash(joinpath(dirname(Base.active_project()),"Manifest.toml")),
        target_nstates=target_nstates, anchor_nstates=anchor_nstates,
        k2_threshold=k2_threshold,
        scale=string(scale), alpha=alpha, alpha_current=alpha_j,
        scalar_delta_max=scalar_delta_max,
        delta_phi=delta_phi, delta_s=delta_s, delta_t2=delta_t2,
        delta_stress=alpha*(stress.energy-vacuum.energy),
        delta_current=current === nothing ? NaN : alpha*(current.energy-vacuum.energy),
        vacuum_energy=vacuum.energy,
        current_energy=current === nothing ? NaN : current.energy,
        current_l2_residual=current === nothing ? NaN : current.l2_residual,
        current_c2_residual=current === nothing ? NaN : current.c2_residual,
        alpha_stress=alpha_t,
        delta_phi_stress=alpha_t*(phi.energy-vacuum.energy),
        delta_s_stress=alpha_t*(singlet.energy-vacuum.energy),
        delta_t2_stress=alpha_t*(tensor2.energy-vacuum.energy),
        local_validation_accepted=isempty(rejection_reasons),
        rejection_reasons=join(rejection_reasons,';'),
        cutoff_verified=false, physical_accepted=false, extrapolation_accepted=false,
        window_covered_singlet=proj_singlet.window_covered,
        window_covered_vector=proj_vector.window_covered,
        window_covered_t2=proj_tensor2.window_covered,
        classifications_vector=join((c.identity for c in proj_vector.classifications),';'),
        level2_fidelities_vector=join((c.level2_fidelity for c in proj_vector.classifications),';'),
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
            alpha * (raw_sprime.energy - vacuum.energy),
        delta_sprime_raw_partner=isnothing(raw_sprime_partner) ? NaN :
            alpha * (raw_sprime_partner.energy - vacuum.energy),
        delta_sprime_k_candidate=isnothing(projected_sprime) ? NaN :
            alpha * (projected_sprime.energy - vacuum.energy),
        k2_sprime_candidate=isnothing(projected_sprime) ? NaN : projected_sprime.k2,
        energy_variance_sprime_candidate=isnothing(projected_sprime) ? NaN :
            projected_sprime.energy_variance,
        dimension_variance_sprime_candidate=isnothing(projected_sprime) ? NaN :
            alpha^2 * projected_sprime.energy_variance,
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
            alpha * (proj_singlet.discarded_energy - vacuum.energy) : NaN,
        descendant_gap_from_s=isfinite(proj_singlet.discarded_energy) ?
            alpha * (proj_singlet.discarded_energy - singlet.energy) : NaN,
        descendant_k2_cft_ratio=isfinite(proj_singlet.k2_discarded_min) ?
            proj_singlet.k2_discarded_min / (4 * delta_s - 2) : NaN,
        descendant_energy_variance=proj_singlet.discarded_energy_variance,
        descendant_dimension_variance=alpha^2*proj_singlet.discarded_energy_variance,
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
        max_l2_residual=max_l2_residual, max_c2_residual=max_c2_residual,
        eigencache_hits=count(d -> d.cache_hit,diagonalization_diagnostics),
        max_eigenvector_overlap=maximum(d.max_overlap_after for d in diagonalization_diagnostics),
        degenerate_clusters_resolved=sum(d.degenerate_clusters_resolved for d in diagonalization_diagnostics),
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
    artifact_dir !== nothing && write_projection_artifacts(artifact_dir, nm, row, projections)
    return row
end

function atomic_fitz_write(writer, path)
    mkpath(dirname(path))
    any(p -> ispath(p) || islink(p),(path,path*".complete.sha256")) &&
        error("Refusing to overwrite existing artifact or completion marker: $path")
    lockdir = path * ".lock"
    mkdir(lockdir)
    temp_path, io = mktemp(dirname(path))
    try
        writer(io)
        flush(io)
        close(io)
        mv(temp_path, path; force=false)
        digest = open(io -> bytes2hex(sha256(io)), path, "r")
        marker_tmp, marker_io = mktemp(dirname(path))
        try
            println(marker_io, digest)
            close(marker_io)
            mv(marker_tmp, path * ".complete.sha256"; force=false)
        finally
            isopen(marker_io) && close(marker_io)
            ispath(marker_tmp) && rm(marker_tmp)
        end
    finally
        isopen(io) && close(io)
        ispath(temp_path) && rm(temp_path)
        rm(lockdir)
    end
end

function write_projection_artifacts(outdir, nm, summary, projections)
    state_rows = NamedTuple[]
    compact = Dict{String,Any}(
        "schema"=>1, "model"=>"ordinary-o5-six-flavor", "nm"=>nm,
        "u1"=>summary.u1, "h1"=>summary.h1, "scale"=>summary.scale,
        "alpha"=>summary.alpha, "vacuum_energy"=>summary.vacuum_energy,
        "scope"=>"fixed-generator fixed-window projection; not a full generator refit bundle",
        "generator_coefficients"=>[summary.coeff_density,summary.coeff_gradient,summary.coeff_field],
        "summary"=>Dict(string(k)=>v for (k,v) in pairs(summary)),
    )
    encode_matrix(m) = Dict("rows"=>size(m,1),"cols"=>size(m,2),
        "real_column_major"=>vec(real.(m)),"imag_column_major"=>vec(imag.(m)))
    for (channel, projection) in pairs(projections)
        compact[string(channel)] = Dict(
            "source_energies"=>projection.scalar_energies,
            "target_energies"=>[s.energy for s in projection.target_vectors],
            "lowering_matrix"=>encode_matrix(projection.lowering_matrix),
            "primary_projector"=>encode_matrix(projection.primary_projector),
            "projected_coefficients"=>encode_matrix(hcat((s.coefficients for s in projection.states)...)),
            "k2_spectrum"=>projection.k2_eigenvalues,
            "window_covered"=>projection.window_covered,
            "omitted_requested_scalars"=>projection.omitted_requested_scalars,
        )
        for (i,state) in enumerate(projection.states)
            classification = projection.classifications[i]
            push!(state_rows, (nm=nm,channel=string(channel),index=i,
                energy=state.energy,delta=summary.alpha*(state.energy-summary.vacuum_energy),
                k2=state.k2,energy_variance=state.energy_variance,
                dimension_variance=summary.alpha^2*state.energy_variance,
                classification=classification.identity,
                level2_fidelity=classification.level2_fidelity,
                gap_from_primary=classification.gap_from_primary))
        end
    end
    write_rows(joinpath(outdir,"n$(nm)_projected_states.csv"),state_rows)
    atomic_fitz_write(joinpath(outdir,"n$(nm)_projection.toml")) do io
        TOML.print(io,compact; sorted=true)
    end
end

function write_rows(path, rows)
    isempty(rows) && error("Cannot publish empty table")
    columns = propertynames(first(rows))
    csv_cell(x) = occursin(r"[,\"\r\n]",string(x)) ?
        "\"" * replace(string(x),"\""=>"\"\"") * "\"" : string(x)
    atomic_fitz_write(path) do io
        println(io, join(string.(columns), ','))
        for row in rows
            propertynames(row) == columns || error("Inconsistent CSV schema")
            println(io, join((csv_cell(getproperty(row, col)) for col in columns), ','))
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
    atomic_fitz_write(path) do io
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

function compute_sector_stage(opt)
    sectors = [("00p",0,0,0,1,opt.nstates), ("00m",0,0,0,-1,opt.anchor_nstates),
        ("10p",1,0,1,1,opt.nstates),("10m",1,0,1,-1,opt.target_nstates),
        ("20p",2,0,0,1,opt.nstates),("20m",2,0,0,-1,opt.target_nstates),
        ("11m",1,1,0,-1,min(opt.nstates,24))]
    selected = opt.sector_select == "all" ? first.(sectors) : split(opt.sector_select,',')
    all(tag -> tag in first.(sectors),selected) || error("Unknown sector-select")
    FuzzifiED.NumThreads = opt.num_th
    rows = NamedTuple[]
    for nm in opt.nms, (tag,q1,q2,parity,ry,count) in sectors
        tag in selected || continue
        println("Sector stage: N=$nm $tag requested=$count")
        workspace_started = fitz_phase_start()
        workspace = build_workspace(nm; sector_mode=:highest,
            highest_weights=((q1,q2,parity),), materialize_observables=false)
        workspace_metrics = fitz_phase_end("workspace", workspace_started;
            allocated_cores=opt.num_th, detail="N=$(nm),$(tag)")
        sector = find_sector(workspace,q1,q2,parity,ry)
        h_terms = SimplifyTerms(workspace.density_terms - opt.u1*workspace.gradient_terms +
            opt.h1*workspace.field_terms)
        levels,diag = diagonalize_sector(workspace,sector,h_terms,(u1=opt.u1,h1=opt.h1);
            nstates=count,eig_tol=opt.eig_tol,ncv=opt.ncv,num_th=opt.num_th,
            cache_dir=opt.cache_dir,cache_only=opt.cache_only,
            checkpoint_dir=opt.checkpoint_dir,resume=opt.resume,
            save_seed=opt.save_seed,seed_noise=opt.seed_noise)
        push!(rows,(nm=nm,sector=tag,states=length(levels),dimension=sector.basis.dim,
            cache_hit=diag.cache_hit,max_h_residual=diag.max_h_residual,
            eigensolve_seconds=diag.eigensolve_seconds,
            workspace_seconds=workspace_metrics.wall_seconds,
            workspace_cpu_seconds=workspace_metrics.cpu_seconds,
            workspace_effective_cores=workspace_metrics.effective_cores,
            operator_effective_cores=get(diag, :operator_effective_cores, 0.0),
            eigensolve_effective_cores=get(diag, :eigensolve_effective_cores, 0.0),
            label_effective_cores=get(diag, :label_effective_cores, 0.0)))
        workspace=nothing; sector=nothing; levels=nothing; h_terms=nothing
        GC.gc()
    end
    write_rows(joinpath(opt.outdir,"sector_receipts.csv"),rows)
end

function main(args=ARGS)
    opt = parse_generator_cli(args)
    opt.stage == :sectors && return compute_sector_stage(opt)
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
            scale=opt.scale,cache_dir=opt.cache_dir,cache_only=opt.cache_only,
            scalar_delta_max=opt.scalar_delta_max,artifact_dir=opt.outdir,
        ))
    end
    data_path = joinpath(opt.outdir, "generator_ope_comparison.csv")
    fit_path = joinpath(opt.outdir, "fit_summary.csv")
    write_rows(data_path, rows)
    accepted_rows = filter(row -> row.extrapolation_accepted, rows)
    length(accepted_rows) >= 3 && write_fit_summary(fit_path, accepted_rows)
    println("comparison: $data_path")
    println("Physical/extrapolation acceptance remains false until independent cutoff and state-identity review.")
    length(accepted_rows) >= 3 && println("fit summary (accepted sizes only): $fit_path")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
