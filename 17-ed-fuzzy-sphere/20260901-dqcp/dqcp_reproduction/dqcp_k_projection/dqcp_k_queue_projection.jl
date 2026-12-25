#!/usr/bin/env julia

# Extend the validated DQCP singlet l=1 generator to non-scalar retest
# channels.  No O(5)-vector-model parameters enter this file.

include(joinpath(@__DIR__, "dqcp_k_projection.jl"))

const QUEUE_THRESHOLDS = (0.1, 0.25, 0.5)

function queue_cli(args)
    opts = Dict(
        "nm" => "6",
        "plan" => joinpath(@__DIR__, "results", "queue_n6", "channel_plan.csv"),
        "generator-dir" => joinpath(@__DIR__, "results", "nm6_default"),
        "states" => "56",
        "target-states" => "72",
        "num-th" => "4",
        "eig-tol" => "1e-9",
        "ncv" => "0",
        "delta-max" => "5.5",
        "e0" => "nan",
        "outdir" => joinpath(@__DIR__, "results", "queue_n6"),
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    result = (
        nm=parse(Int, opts["nm"]), plan=abspath(opts["plan"]),
        generator_dir=abspath(opts["generator-dir"]),
        nstates=parse(Int, opts["states"]),
        target_nstates=parse(Int, opts["target-states"]),
        num_th=parse(Int, opts["num-th"]), eig_tol=parse(Float64, opts["eig-tol"]),
        ncv=parse(Int, opts["ncv"]), delta_max=parse(Float64, opts["delta-max"]),
        e0=parse(Float64, opts["e0"]), outdir=abspath(opts["outdir"]),
    )
    result.nm in keys(TUNED_V_OVER_U) || error("No registered DQCP tuning for N=$(result.nm)")
    result.nstates >= 8 || error("--states must be at least 8")
    result.target_nstates >= result.nstates || error("target count must be >= source count")
    isfinite(result.e0) || error("--e0 must be supplied from the same-N DQCP spectrum")
    return result
end

function read_simple_csv(path)
    lines = readlines(path)
    length(lines) >= 2 || error("CSV has no data: $path")
    names = Symbol.(split(lines[1], ','))
    return [NamedTuple{Tuple(names)}(Tuple(split(line, ','))) for line in lines[2:end]]
end

parse_flag(value) = lowercase(value) == "true"

function validated_generator(nm, directory)
    summary = only(read_simple_csv(joinpath(directory, "summary.csv")))
    parse(Int, summary.nm) == nm || error("Generator artifact N does not match requested N")
    summary.model_id == MODEL_ID || error("Generator artifact is not the SO(5) DQCP model")
    parse(Int, summary.nf) == 4 || error("Generator artifact is not four-flavour")
    parse(Int, summary.ne) == 2nm || error("Generator artifact is not half-filled")
    summary.selected_generator == "fitted_dqcp_generator" || error(
        "Queue extension requires a fitted DQCP generator; got $(summary.selected_generator)",
    )
    parse_flag(summary.generator_fit_accepted) || error("Generator fit rank/calibration gate failed")
    parse_flag(summary.generator_holdout_gate) || error("phi/T holdout gate failed")
    parse_flag(summary.generator_nonregression_gate) || error("vacuum non-regression gate failed")
    parse_flag(summary.generator_condition_gate) || error("generator condition gate failed")
    parse_flag(summary.k2_singlet_accepted) || error("baseline singlet K2 gate failed")
    parse_flag(summary.k2_vector_accepted) || error("baseline vector K2 gate failed")
    parse_flag(summary.k2_tensor_accepted) || error("baseline tensor K2 gate failed")
    spec = dqcp_model_spec(nm, parse(Float64, summary.u0), parse(Float64, summary.v0))
    candidates = dqcp_local_generator_candidates(spec; include_gradient=false)
    coefficient_rows = read_simple_csv(joinpath(directory, "generator_coefficients.csv"))
    sort!(coefficient_rows; by=row -> parse(Int, row.candidate_index))
    names = [row.candidate_name for row in coefficient_rows]
    names == candidates.names || error("Generator candidate convention changed")
    coefficients = parse.(Float64, getproperty.(coefficient_rows, :fitted_coefficient))
    terms = SimplifyTerms(coefficients' * candidates.components)
    return (
        spec=spec, terms=terms, coefficients=coefficients,
        alpha=parse(Float64, summary.alpha_current), summary=summary,
    )
end

function make_sector(cfs, qnf, labels, tag)
    return (tag=tag, basis=Basis(cfs, collect(labels), qnf))
end

function we_norm_weight(spin, target_spin)
    target_spin == spin + 1 && return (2spin + 3) / (spin + 1)
    target_spin == spin - 1 && spin > 0 && return (2spin - 1) / spin
    error("A rank-one q=0 tensor only reaches ell +/- 1")
end

function spin_k2_analysis(
    terms, source_sector, target_sector, source_levels, target_levels,
    spin, c2, queue_energy_ceiling; channel,
)
    source_ceiling = maximum(row.energy for row in source_levels)
    target_ceiling = maximum(row.energy for row in target_levels)
    analysis_ceiling = min(source_ceiling, target_ceiling) - 1e-8
    sources = sort(filter(source_levels) do row
        row.ell == spin && near(row.c2, c2) && row.energy < analysis_ceiling
    end; by=row -> row.energy)
    isempty(sources) && error("$channel: no source states below the common cutoff")
    target_spins = filter(value -> value >= 0, (spin - 1, spin + 1))
    targets = sort(filter(target_levels) do row
        row.ell in target_spins && near(row.c2, c2) && row.energy < analysis_ceiling
    end; by=row -> row.energy)
    operator = OpMat(
        Operator(source_sector.basis, target_sector.basis, terms; red_q=1);
        num_th=FuzzifiED.NumThreads, disp_std=false,
    )
    k2 = zeros(ComplexF64, length(sources), length(sources))
    target_counts = String[]
    for target_spin in target_spins
        selected = filter(row -> row.ell == target_spin, targets)
        push!(target_counts, "$(target_spin):$(length(selected))")
        isempty(selected) && continue
        lambda = Matrix{ComplexF64}(undef, length(selected), length(sources))
        for i in eachindex(selected), j in eachindex(sources)
            element = selected[i].state' * operator * sources[j].state
            lambda[i, j] = selected[i].energy < sources[j].energy - 1e-10 ? element : 0
        end
        k2 .+= we_norm_weight(spin, target_spin) .* (lambda' * lambda)
    end
    hermiticity_error = norm(k2 - k2') / max(norm(k2), eps())
    k2h = Hermitian((k2 + k2') / 2)
    decomposition = eigen(k2h)
    order = sortperm(real.(decomposition.values))
    values = real.(decomposition.values[order])
    mode_vectors = decomposition.vectors[:, order]
    hdiag = Diagonal([row.energy for row in sources])
    mode_rows = NamedTuple[]
    for mode in eachindex(values)
        coeff = mode_vectors[:, mode]
        energy = real(coeff' * hdiag * coeff)
        energy2 = real(coeff' * hdiag * hdiag * coeff)
        push!(mode_rows, (
            model_id=MODEL_ID, nm=0, channel_id=channel, spin=spin, c2=c2,
            mode_index=mode, k2=max(values[mode], 0.0), energy=energy,
            energy_variance=max(energy2 - energy^2, 0.0),
            dominant_raw_index=argmax(abs2.(coeff)),
            dominant_raw_weight=maximum(abs2.(coeff)),
            raw_mixing=join(abs2.(coeff), ';'),
        ))
    end
    raw_rows = NamedTuple[]
    for i in eachindex(sources)
        weights = [sum((abs2(mode_vectors[i, j]) for j in eachindex(values) if values[j] <= th); init=0.0)
                   for th in QUEUE_THRESHOLDS]
        nearest = argmax(abs2.(mode_vectors[i, :]))
        push!(raw_rows, (
            model_id=MODEL_ID, nm=0, channel_id=channel, spin=spin, c2=c2,
            raw_index=i, energy=sources[i].energy,
            raw_k2_expectation=max(real(k2h[i, i]), 0.0),
            primary_weight_t0p10=weights[1], primary_weight_t0p25=weights[2],
            primary_weight_t0p50=weights[3], nearest_mode=nearest,
            nearest_mode_k2=max(values[nearest], 0.0),
            nearest_mode_weight=abs2(mode_vectors[i, nearest]),
        ))
    end
    below = count(value -> value <= 0.25, values)
    below01 = count(value -> value <= 0.1, values)
    below05 = count(value -> value <= 0.5, values)
    lower = isempty(filter(value -> value <= 0.25, values)) ? 0.0 :
        maximum(filter(value -> value <= 0.25, values))
    upper = isempty(filter(value -> value > 0.25, values)) ? Inf :
        minimum(filter(value -> value > 0.25, values))
    diagnostics = (
        source_state_count=length(sources), target_state_count=length(targets),
        target_spin_counts=join(target_counts, ';'),
        operator_nnz=operator.nel,
        max_source_l2_residual=maximum(row.l2_residual for row in sources),
        max_source_c2_residual=maximum(row.c2_residual for row in sources),
        max_target_l2_residual=isempty(targets) ? 0.0 :
            maximum(row.l2_residual for row in targets),
        max_target_c2_residual=isempty(targets) ? 0.0 :
            maximum(row.c2_residual for row in targets),
        source_global_ceiling=source_ceiling, target_global_ceiling=target_ceiling,
        analysis_ceiling=analysis_ceiling,
        source_queue_closure_margin=source_ceiling - queue_energy_ceiling,
        target_queue_closure_margin=target_ceiling - queue_energy_ceiling,
        threshold_count_t0p10=below01, threshold_count_t0p25=below,
        threshold_count_t0p50=below05, kept_max_t0p25=lower,
        discarded_min_t0p25=upper, threshold_gap_t0p25=upper - lower,
        hermiticity_error=hermiticity_error,
    )
    return mode_rows, raw_rows, diagnostics
end

function queue_run(opt)
    FuzzifiED.NumThreads = opt.num_th
    generator = validated_generator(opt.nm, opt.generator_dir)
    plan = read_simple_csv(opt.plan)
    reachable = filter(row -> row.plan_status == "reachable", plan)
    isempty(reachable) && error("Channel plan has no reachable channels")
    workspace = build_workspace(generator.spec)
    cfs = workspace.cfs00
    qnf = workspace.qnf00
    cache = Dict{NTuple{5, Int}, Any}()
    function levels_for(labels)
        return get!(cache, labels) do
            tag = "P$(labels[1])_Z$(labels[2])$(labels[3])_X$(labels[4])_Ry$(labels[5])"
            sector = make_sector(cfs, qnf, labels, tag)
            # A discrete sector is a source for one spin parity and a target
            # for the opposite one.  Use the larger count for both roles so a
            # cache hit cannot silently reverse the cutoff policy.
            count = opt.target_nstates
            levels, diagnostics = diagonalize_sector(
                sector, workspace.h_terms, workspace.l2_terms, workspace.c2_terms, count;
                eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
            )
            (sector=sector, levels=levels, diagnostics=diagnostics)
        end
    end
    queue_energy_ceiling = opt.e0 + opt.delta_max / generator.alpha
    all_modes = NamedTuple[]
    all_raw = NamedTuple[]
    channel_rows = NamedTuple[]
    for row in reachable
        spin = parse(Int, row.spin)
        c2 = parse(Float64, row.c2)
        source_labels = (
            parse(Int, row.particle_hole), parse(Int, row.cartan_x1),
            parse(Int, row.cartan_x2), parse(Int, row.exchange_x),
            parse(Int, row.source_ry),
        )
        target_labels = (source_labels[1:4]..., parse(Int, row.target_ry))
        source = levels_for(source_labels)
        target = levels_for(target_labels)
        modes, raw, diag = spin_k2_analysis(
            generator.terms, source.sector, target.sector, source.levels, target.levels,
            spin, c2, queue_energy_ceiling; channel=row.channel_id,
        )
        append!(all_modes, [merge(mode, (nm=opt.nm,)) for mode in modes])
        append!(all_raw, [merge(item, (nm=opt.nm,)) for item in raw])
        push!(channel_rows, (
            model_id=MODEL_ID, nm=opt.nm, channel_id=row.channel_id,
            so5_rep=row.so5_rep, spin=spin, parity=row.parity, c2=c2,
            particle_hole=source_labels[1], cartan_x1=source_labels[2],
            cartan_x2=source_labels[3], exchange_x=source_labels[4],
            source_ry=source_labels[5], target_ry=target_labels[5],
            queue_count=parse(Int, row.queue_count),
            source_basis_dimension=source.sector.basis.dim,
            target_basis_dimension=target.sector.basis.dim,
            source_state_count=diag.source_state_count,
            target_state_count=diag.target_state_count,
            target_spin_counts=diag.target_spin_counts,
            operator_nnz=diag.operator_nnz,
            source_max_h_residual=source.diagnostics.max_h_residual,
            target_max_h_residual=target.diagnostics.max_h_residual,
            max_source_l2_residual=diag.max_source_l2_residual,
            max_source_c2_residual=diag.max_source_c2_residual,
            max_target_l2_residual=diag.max_target_l2_residual,
            max_target_c2_residual=diag.max_target_c2_residual,
            source_global_ceiling=diag.source_global_ceiling,
            target_global_ceiling=diag.target_global_ceiling,
            queue_energy_ceiling=queue_energy_ceiling,
            source_queue_closure_margin=diag.source_queue_closure_margin,
            target_queue_closure_margin=diag.target_queue_closure_margin,
            threshold_count_t0p10=diag.threshold_count_t0p10,
            threshold_count_t0p25=diag.threshold_count_t0p25,
            threshold_count_t0p50=diag.threshold_count_t0p50,
            kept_max_t0p25=diag.kept_max_t0p25,
            discarded_min_t0p25=diag.discarded_min_t0p25,
            threshold_gap_t0p25=diag.threshold_gap_t0p25,
            hermiticity_error=diag.hermiticity_error,
            cutoff_closed=diag.source_queue_closure_margin > 0 &&
                diag.target_queue_closure_margin > 0,
            generator_artifact=opt.generator_dir,
            status="dqcp_k_queue_channel_computed",
        ))
        println("completed $(row.channel_id): $(length(raw)) states, " *
                "K2<=0.25 $(diag.threshold_count_t0p25), " *
                "closure $(diag.source_queue_closure_margin), $(diag.target_queue_closure_margin)")
    end
    mkpath(opt.outdir)
    write_rows(joinpath(opt.outdir, "k2_modes.csv"), all_modes)
    write_rows(joinpath(opt.outdir, "raw_level_metrics.csv"), all_raw)
    write_rows(joinpath(opt.outdir, "channel_diagnostics.csv"), channel_rows)
    return channel_rows
end

function queue_main(args=ARGS)
    queue_run(queue_cli(args))
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && queue_main()
