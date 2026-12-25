#!/usr/bin/env julia

# Isolated, rollback-safe quick test of certified reduced-basis emulation for
# the actual four-flavour, half-filled SO(5) DQCP Hamiltonian.  This script
# reuses the production model/sector definitions but does not read or modify
# production caches.

using FuzzifiED
using LinearAlgebra
using Printf
using Random
using TOML

const DQCP_SOURCE = normpath(joinpath(
    @__DIR__, "..", "science_first_repo_20260910", "dqcp_reproduction",
    "dqcp_k_projection", "dqcp_k_projection.jl",
))
include(DQCP_SOURCE)

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true

function parse_quick_cli(args)
    opts = Dict{String,String}(
        "nm" => "5",
        "v-min" => "-0.94",
        "v-max" => "-0.78",
        "queries" => "41",
        "candidates" => "33",
        "holdouts" => "12",
        "max-rank" => "8",
        "rb-tol" => "1e-8",
        "eig-tol" => "1e-10",
        "num-th" => "4",
        "online-repeats" => "500",
        "seed" => "20260912",
        "outdir" => joinpath(@__DIR__, "results_nm5"),
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    result = (
        nm=parse(Int, opts["nm"]),
        vmin=parse(Float64, opts["v-min"]),
        vmax=parse(Float64, opts["v-max"]),
        nqueries=parse(Int, opts["queries"]),
        ncandidates=parse(Int, opts["candidates"]),
        nholdouts=parse(Int, opts["holdouts"]),
        maxrank=parse(Int, opts["max-rank"]),
        rb_tol=parse(Float64, opts["rb-tol"]),
        eig_tol=parse(Float64, opts["eig-tol"]),
        num_th=parse(Int, opts["num-th"]),
        online_repeats=parse(Int, opts["online-repeats"]),
        seed=parse(Int, opts["seed"]),
        outdir=abspath(opts["outdir"]),
    )
    result.nm >= 4 || error("--nm must be at least 4")
    result.vmin < result.vmax || error("--v-min must be less than --v-max")
    result.nqueries >= 11 || error("--queries must be at least 11")
    result.ncandidates >= 5 || error("--candidates must be at least 5")
    result.nholdouts >= 10 || error("--holdouts must be at least 10")
    result.maxrank >= 2 || error("--max-rank must be at least 2")
    result.rb_tol > 0 || error("--rb-tol must be positive")
    result.eig_tol > 0 || error("--eig-tol must be positive")
    result.num_th >= 1 || error("--num-th must be positive")
    result.online_repeats >= 1 || error("--online-repeats must be positive")
    return result
end

function build_affine_dqcp(opt)
    started = time_ns()
    spec = dqcp_model_spec(opt.nm, 1.0, (opt.vmin + opt.vmax) / 2)
    assert_dqcp_model(spec)
    qnd = dqcp_qnd(opt.nm)
    qnf = dqcp_qnf(opt.nm)
    no = spec.nm * spec.nf
    cfs = Confs(no, [spec.ne, 0, 0, 0], qnd)
    sector = (
        tag="q00_P+_W+++_Ry+",
        basis=Basis(cfs, [1, 1, 1, 1, 1], qnf),
    )
    sector.basis.dim >= 4 || error("Selected DQCP sector is too small")

    density_terms = SimplifyTerms(GetDenIntTerms(spec.nm, spec.nf, [1.0]))
    pair_terms = SimplifyTerms(
        GetPairIntTerms(spec.nm, spec.nf, [1.0], spec.omega),
    )
    density_mat = OpMat(
        Operator(sector.basis, density_terms);
        num_th=opt.num_th, disp_std=false,
    )
    pair_mat = OpMat(
        Operator(sector.basis, pair_terms);
        num_th=opt.num_th, disp_std=false,
    )
    l2_mat = OpMat(
        Operator(sector.basis, GetL2Terms(spec.nm, spec.nf));
        num_th=opt.num_th, disp_std=false,
    )
    c2_mat = OpMat(
        Operator(sector.basis, GetC2Terms(spec.nm, spec.nf, :Sp));
        num_th=opt.num_th, disp_std=false,
    )
    setup_seconds = (time_ns() - started) / 1e9
    return (
        spec=spec, cfs=cfs, sector=sector,
        density_terms=density_terms, pair_terms=pair_terms,
        density_mat=density_mat, pair_mat=pair_mat,
        l2_mat=l2_mat, c2_mat=c2_mat,
        setup_seconds=setup_seconds,
    )
end

function full_hamiltonian(model, v, num_th)
    terms = SimplifyTerms(model.density_terms + v * model.pair_terms)
    return OpMat(
        Operator(model.sector.basis, terms);
        num_th=num_th, disp_std=false,
    )
end

function exact_ground(model, v, opt; guess=nothing)
    started = time_ns()
    hmat = full_hamiltonian(model, v, opt.num_th)
    dim = model.sector.basis.dim
    ncv = min(max(16, 4), dim)
    values, vectors = if isnothing(guess)
        GetEigensystem(
            hmat, 1; tol=opt.eig_tol, ncv=ncv,
            num_th=opt.num_th, disp_std=false,
        )
    else
        GetEigensystem(
            hmat, 1; tol=opt.eig_tol, ncv=ncv,
            initvec=Vector{Float64}(guess),
            num_th=opt.num_th, disp_std=false,
        )
    end
    energy = real(values[1])
    state = Vector{Float64}(real.(vectors[:, 1]))
    state ./= norm(state)
    residual = norm(hmat * state - energy * state) /
        max(norm(hmat * state), abs(energy), 1.0)
    all(isfinite, state) && isfinite(energy) || error("Non-finite exact eigenpair")
    residual <= max(100opt.eig_tol, 1e-8) || error(
        "Exact eigensolver residual $residual exceeds the physics gate",
    )
    return (
        energy=energy, state=state, hmat=hmat,
        residual=residual, seconds=(time_ns() - started) / 1e9,
    )
end

function affine_action_error(model, v, opt, rng)
    x = randn(rng, model.sector.basis.dim)
    x ./= norm(x)
    direct = full_hamiltonian(model, v, opt.num_th) * x
    affine = model.density_mat * x + v * (model.pair_mat * x)
    return norm(direct - affine) / max(norm(direct), eps())
end

function append_snapshot(Q, W0, W1, vector, model, sigma)
    v = copy(vector)
    if size(Q, 2) > 0
        v .-= Q * (Q' * v)
        v .-= Q * (Q' * v)
    end
    nv = norm(v)
    # A nearly converged Ritz vector can add a small but physically relevant
    # direction: ||H|| amplifies a 1e-9 state component into a 1e-7 residual.
    # Reject only at a scale comparable to the exact eigensolver accuracy.
    nv > 1e-12 || return (Q=Q, W0=W0, W1=W1, added=false)
    v ./= nv
    w0 = model.density_mat * v - sigma * v
    w1 = model.pair_mat * v
    return (
        Q=hcat(Q, v), W0=hcat(W0, w0), W1=hcat(W1, w1), added=true,
    )
end

function rb_matrices(Q, W0, W1)
    A0 = Matrix(Symmetric(Q' * W0))
    A1 = Matrix(Symmetric(Q' * W1))
    # Compute the residual Gram blocks from the orthogonal complements rather
    # than as B - A'A.  The two expressions are identical in exact arithmetic,
    # but the complement form avoids the sqrt(eps) cancellation floor when the
    # reduced space is already almost invariant.
    R0 = W0 - Q * A0
    R1 = W1 - Q * A1
    return (
        A0=A0,
        A1=A1,
        C00=R0' * R0,
        C01=R0' * R1,
        C10=R1' * R0,
        C11=R1' * R1,
    )
end

function reduced_eigen(mats, v, sigma)
    decomposition = eigen(Symmetric(mats.A0 + v * mats.A1))
    lambda = decomposition.values[1]
    y = decomposition.vectors[:, 1]
    return lambda + sigma, y, lambda
end

function residual_formula(mats, v, lambda, y)
    gram = mats.C00 + v * (mats.C01 + mats.C10) + v^2 * mats.C11
    residual_squared = real(dot(y, gram * y))
    return sqrt(max(residual_squared, 0.0))
end

function build_greedy_rbm(model, opt; verbose=true)
    started = time_ns()
    dim = model.sector.basis.dim
    midpoint = (opt.vmin + opt.vmax) / 2
    initial = exact_ground(model, midpoint, opt)
    sigma = initial.energy
    Q = zeros(Float64, dim, 0)
    W0 = zeros(Float64, dim, 0)
    W1 = zeros(Float64, dim, 0)
    pts = Float64[]
    exact_seconds = initial.seconds
    added = append_snapshot(Q, W0, W1, initial.state, model, sigma)
    Q, W0, W1 = added.Q, added.W0, added.W1
    push!(pts, midpoint)
    candidates = collect(range(opt.vmin, opt.vmax; length=opt.ncandidates))
    history = NamedTuple[]
    max_residual = Inf

    while size(Q, 2) <= opt.maxrank
        mats = rb_matrices(Q, W0, W1)
        worst_v = midpoint
        worst_residual = -Inf
        worst_y = nothing
        for v in candidates
            _, y, lambda = reduced_eigen(mats, v, sigma)
            residual = residual_formula(mats, v, lambda, y)
            if residual > worst_residual
                worst_v = v
                worst_residual = residual
                worst_y = y
            end
        end
        max_residual = worst_residual
        push!(history, (
            rank=size(Q, 2), worst_v=worst_v,
            max_certified_residual=worst_residual,
        ))
        verbose && @printf("  RB rank=%d worst residual=%.3e at V0=%.6f\n",
            size(Q, 2), worst_residual, worst_v)
        worst_residual <= opt.rb_tol && break
        size(Q, 2) == opt.maxrank && break
        any(isapprox(worst_v, p; atol=1e-13, rtol=0) for p in pts) && break
        guess = Q * worst_y
        snapshot = exact_ground(model, worst_v, opt; guess=guess)
        exact_seconds += snapshot.seconds
        appended = append_snapshot(Q, W0, W1, snapshot.state, model, sigma)
        appended.added || break
        Q, W0, W1 = appended.Q, appended.W0, appended.W1
        push!(pts, worst_v)
    end
    mats = rb_matrices(Q, W0, W1)
    orthogonality_error = opnorm(Q' * Q - I, Inf)
    orthogonality_error <= 1e-10 || error(
        "Reduced basis lost orthogonality: $orthogonality_error",
    )
    return (
        sigma=sigma, Q=Q, W0=W0, W1=W1, mats=mats, pts=pts,
        max_residual=max_residual, history=history,
        exact_seconds=exact_seconds,
        seconds=(time_ns() - started) / 1e9,
        orthogonality_error=orthogonality_error,
    )
end

function emulate(rbm, v; with_state=false)
    energy, y, lambda = reduced_eigen(rbm.mats, v, rbm.sigma)
    residual = residual_formula(rbm.mats, v, lambda, y)
    state = with_state ? rbm.Q * y : Float64[]
    return (energy=energy, y=y, state=state, residual=residual, lambda=lambda)
end

function state_diagnostics(model, state)
    l2_state = model.l2_mat * state
    c2_state = model.c2_mat * state
    l2 = real(dot(state, l2_state))
    c2 = real(dot(state, c2_state))
    return (
        l2=l2, c2=c2,
        l2_residual=norm(l2_state - l2 * state),
        c2_residual=norm(c2_state - c2 * state),
    )
end

function off_snapshot_holdouts(rbm, opt, rng)
    values = Float64[]
    while length(values) < opt.nholdouts
        v = opt.vmin + rand(rng) * (opt.vmax - opt.vmin)
        any(abs(v - p) < 1e-8 for p in rbm.pts) && continue
        any(abs(v - p) < 1e-10 for p in values) && continue
        push!(values, v)
    end
    sort!(values)
    return values
end

function validate_holdouts(model, rbm, opt, holdouts)
    rows = NamedTuple[]
    exact_seconds = 0.0
    for v in holdouts
        exact = exact_ground(model, v, opt)
        exact_seconds += exact.seconds
        pred = emulate(rbm, v; with_state=true)
        hstate = model.density_mat * pred.state + v * (model.pair_mat * pred.state)
        direct_residual = norm(hstate - pred.energy * pred.state)
        exact_slope = real(dot(exact.state, model.pair_mat * exact.state))
        rb_slope = real(dot(pred.y, rbm.mats.A1 * pred.y))
        step = min(1e-5, 0.1 * min(v - opt.vmin, opt.vmax - v))
        step > 0 || error("Holdout lies on the parameter boundary")
        finite_difference_slope = (
            emulate(rbm, v + step).energy - emulate(rbm, v - step).energy
        ) / (2step)
        diag = state_diagnostics(model, pred.state)
        push!(rows, (
            v0=v,
            exact_energy=exact.energy,
            rb_energy=pred.energy,
            energy_error=pred.energy - exact.energy,
            ritz_upper_bound=pred.energy + 1e-10 >= exact.energy,
            exact_residual=exact.residual,
            certified_residual=pred.residual,
            direct_residual=direct_residual,
            residual_formula_abs_error=abs(pred.residual - direct_residual),
            fidelity=abs(dot(exact.state, pred.state))^2,
            exact_slope=exact_slope,
            rb_slope=rb_slope,
            slope_abs_error=abs(rb_slope - exact_slope),
            finite_difference_slope=finite_difference_slope,
            rb_vs_finite_difference_abs_error=abs(rb_slope - finite_difference_slope),
            l2=diag.l2,
            c2=diag.c2,
            l2_residual=diag.l2_residual,
            c2_residual=diag.c2_residual,
        ))
    end
    return rows, exact_seconds
end

function benchmark_exact_scan(model, opt, query_values)
    rows = NamedTuple[]
    started = time_ns()
    guess = nothing
    for v in query_values
        exact = exact_ground(model, v, opt; guess=guess)
        push!(rows, (v0=v, exact_energy=exact.energy, exact_residual=exact.residual))
        guess = exact.state
    end
    return rows, (time_ns() - started) / 1e9
end

function benchmark_online(rbm, query_values, repeats)
    checksum = 0.0
    started = time_ns()
    for _ in 1:repeats, v in query_values
        checksum += emulate(rbm, v).energy
    end
    seconds_per_scan = (time_ns() - started) / 1e9 / repeats
    isfinite(checksum) || error("Non-finite online checksum")
    return seconds_per_scan, checksum
end

function write_csv(path, rows)
    isempty(rows) && return
    mkpath(dirname(path))
    columns = propertynames(first(rows))
    open(path, "w") do io
        println(io, join(string.(columns), ','))
        for row in rows
            println(io, join((string(getproperty(row, col)) for col in columns), ','))
        end
    end
end

function main_quick(args=ARGS)
    opt = parse_quick_cli(args)
    mkpath(opt.outdir)
    Random.seed!(opt.seed)
    rng = MersenneTwister(opt.seed)
    FuzzifiED.NumThreads = opt.num_th

    println("SO(5) DQCP certified ground-state RBM quick test")
    println("model=four-flavour Sp(2), Ne=2*N_orb, density + pairing")
    println("N_orb=$(opt.nm), V0 in [$(opt.vmin), $(opt.vmax)]")
    model = build_affine_dqcp(opt)
    println("sector=$(model.sector.tag), dim=$(model.sector.basis.dim), configurations=$(model.cfs.ncf)")
    @printf("shared basis/operator setup %.3f s\n", model.setup_seconds)

    # Warm up the exact path once so the benchmark measures the numerical work,
    # not Julia's first-call compilation.  The warmup is not a training snapshot.
    midpoint = (opt.vmin + opt.vmax) / 2
    warm_exact = exact_ground(model, midpoint, opt)
    exact_ground(model, midpoint, opt; guess=warm_exact.state)

    # Compile the RB construction and online kernels outside the timed run.
    # With --compiled-modules=no this is essential for a fair numerical-method
    # comparison: Julia JIT latency is a process/runtime property shared by both
    # methods, not an offline RB cost that recurs in a parameter campaign.
    warm_opt = merge(opt, (ncandidates=5, maxrank=2, rb_tol=0.0))
    warm_rbm = build_greedy_rbm(model, warm_opt; verbose=false)
    emulate(warm_rbm, midpoint; with_state=true)
    benchmark_online(warm_rbm, [midpoint], 1)

    affine_errors = [
        affine_action_error(model, v, opt, rng)
        for v in (opt.vmin, midpoint, opt.vmax)
    ]
    max_affine_error = maximum(affine_errors)
    @printf("max affine-action mismatch %.3e\n", max_affine_error)
    max_affine_error <= 1e-12 || error("Affine Hamiltonian gate failed")

    println("building residual-greedy reduced basis ...")
    rbm = build_greedy_rbm(model, opt)
    println("snapshot V0 values = $(join(round.(rbm.pts; digits=8), ", "))")

    query_values = collect(range(opt.vmin, opt.vmax; length=opt.nqueries))
    exact_scan, exact_scan_seconds = benchmark_exact_scan(model, opt, query_values)
    online_seconds, _ = benchmark_online(rbm, query_values, opt.online_repeats)
    rb_scan = [
        (v0=v, rb_energy=emulate(rbm, v).energy,
         certified_residual=emulate(rbm, v).residual)
        for v in query_values
    ]
    scan_rows = [merge(exact_scan[i], rb_scan[i], (
        energy_error=rb_scan[i].rb_energy - exact_scan[i].exact_energy,
        ritz_upper_bound=rb_scan[i].rb_energy + 1e-10 >= exact_scan[i].exact_energy,
    )) for i in eachindex(query_values)]

    holdouts = off_snapshot_holdouts(rbm, opt, rng)
    validation_rows, validation_seconds = validate_holdouts(
        model, rbm, opt, holdouts,
    )

    max_energy_error = maximum(abs(row.energy_error) for row in validation_rows)
    min_fidelity = minimum(row.fidelity for row in validation_rows)
    max_residual_formula_error = maximum(
        row.residual_formula_abs_error for row in validation_rows
    )
    max_slope_error = maximum(row.slope_abs_error for row in validation_rows)
    max_slope_relative_error = maximum(
        row.slope_abs_error / max(abs(row.exact_slope), eps())
        for row in validation_rows
    )
    max_slope_fd_error = maximum(
        row.rb_vs_finite_difference_abs_error for row in validation_rows
    )
    max_l2_residual = maximum(row.l2_residual for row in validation_rows)
    max_c2_residual = maximum(row.c2_residual for row in validation_rows)
    all_ritz = all(row.ritz_upper_bound for row in validation_rows) &&
        all(row.ritz_upper_bound for row in scan_rows)

    production_speedup = exact_scan_seconds / (rbm.seconds + online_seconds)
    validation_inclusive_speedup = exact_scan_seconds /
        (rbm.seconds + online_seconds + validation_seconds)
    setup_inclusive_speedup = (model.setup_seconds + exact_scan_seconds) /
        (model.setup_seconds + rbm.seconds + online_seconds)
    rank_fraction = size(rbm.Q, 2) / opt.nqueries
    stored_rb_bytes = Base.summarysize(rbm.Q) + Base.summarysize(rbm.W0) +
        Base.summarysize(rbm.W1) + Base.summarysize(rbm.mats)

    gates = Dict(
        "affine_action_le_1e-12" => max_affine_error <= 1e-12,
        "at_least_10_off_snapshot_holdouts" => length(holdouts) >= 10,
        "ritz_upper_bound_all_points" => all_ritz,
        "candidate_residual_le_requested_tolerance" => rbm.max_residual <= opt.rb_tol,
        "residual_formula_abs_error_le_1e-8" => max_residual_formula_error <= 1e-8,
        "energy_abs_error_le_5e-4" => max_energy_error <= 5e-4,
        "slope_relative_le_1e-7_or_absolute_le_1e-9" =>
            max_slope_relative_error <= 1e-7 || max_slope_error <= 1e-9,
        "rb_slope_matches_finite_difference_le_1e-8" => max_slope_fd_error <= 1e-8,
        "rank_below_half_query_count" => rank_fraction < 0.5,
        "production_scan_speedup_ge_2" => production_speedup >= 2.0,
        "validation_inclusive_speedup_ge_2" => validation_inclusive_speedup >= 2.0,
        "l2_c2_state_residuals_le_1e-7" => max(max_l2_residual, max_c2_residual) <= 1e-7,
    )
    physics_pass = all(gates[key] for key in (
        "affine_action_le_1e-12",
        "at_least_10_off_snapshot_holdouts",
        "ritz_upper_bound_all_points",
        "candidate_residual_le_requested_tolerance",
        "residual_formula_abs_error_le_1e-8",
        "energy_abs_error_le_5e-4",
        "slope_relative_le_1e-7_or_absolute_le_1e-9",
        "rb_slope_matches_finite_difference_le_1e-8",
        "l2_c2_state_residuals_le_1e-7",
    ))
    performance_pass = gates["rank_below_half_query_count"] &&
        gates["production_scan_speedup_ge_2"]

    summary = Dict(
        "model" => Dict(
            "family" => MODEL_FAMILY,
            "model_id" => MODEL_ID,
            "nm" => opt.nm,
            "nf" => model.spec.nf,
            "ne" => model.spec.ne,
            "sector" => model.sector.tag,
            "basis_dimension" => model.sector.basis.dim,
            "configuration_count" => model.cfs.ncf,
            "hamiltonian" => "H_density + V0*H_pair",
            "v_min" => opt.vmin,
            "v_max" => opt.vmax,
        ),
        "reduced_basis" => Dict(
            "rank" => size(rbm.Q, 2),
            "rank_fraction_of_query_count" => rank_fraction,
            "snapshot_v0" => rbm.pts,
            "candidate_max_certified_residual" => rbm.max_residual,
            "orthogonality_error" => rbm.orthogonality_error,
            "stored_bytes_estimate" => stored_rb_bytes,
        ),
        "accuracy" => Dict(
            "holdout_count" => length(holdouts),
            "max_affine_action_relative_error" => max_affine_error,
            "max_holdout_energy_abs_error" => max_energy_error,
            "min_holdout_state_fidelity" => min_fidelity,
            "max_residual_formula_abs_error" => max_residual_formula_error,
            "max_slope_abs_error" => max_slope_error,
            "max_slope_relative_error" => max_slope_relative_error,
            "max_rb_slope_finite_difference_abs_error" => max_slope_fd_error,
            "max_l2_residual" => max_l2_residual,
            "max_c2_residual" => max_c2_residual,
            "all_ritz_upper_bounds" => all_ritz,
        ),
        "timing_seconds" => Dict(
            "shared_setup" => model.setup_seconds,
            "exact_scan" => exact_scan_seconds,
            "rb_training" => rbm.seconds,
            "rb_exact_snapshot_component" => rbm.exact_seconds,
            "rb_online_scan" => online_seconds,
            "off_snapshot_validation" => validation_seconds,
            "production_scan_speedup" => production_speedup,
            "validation_inclusive_speedup" => validation_inclusive_speedup,
            "setup_inclusive_speedup" => setup_inclusive_speedup,
        ),
        "gates" => gates,
        "decision" => Dict(
            "physics_pass" => physics_pass,
            "performance_pass" => performance_pass,
            "overall" => physics_pass && performance_pass ?
                "GO_for_larger_fixed_sector_parameter_scans" :
                physics_pass ? "PHYSICS_GO_PERFORMANCE_CONDITIONAL" : "NO_GO",
            "scope" => "ground-state energy and coupling derivative in one fixed SO(5) DQCP symmetry sector",
            "not_certified" => "multi-state identity, degenerate projectors, K-dagger-K, OPE, continuum DQCP",
        ),
    )

    summary_path = joinpath(opt.outdir, "summary.toml")
    open(summary_path, "w") do io
        TOML.print(io, summary; sorted=true)
    end
    write_csv(joinpath(opt.outdir, "greedy_history.csv"), rbm.history)
    write_csv(joinpath(opt.outdir, "scan_comparison.csv"), scan_rows)
    write_csv(joinpath(opt.outdir, "holdout_validation.csv"), validation_rows)

    println()
    println("QUICK TEST SUMMARY")
    @printf("physics accuracy: %s\n", physics_pass ? "PASS" : "FAIL")
    @printf("performance:      %s\n", performance_pass ? "PASS" : "CONDITIONAL")
    @printf("rank/query count: %d/%d (%.3f)\n", size(rbm.Q, 2), opt.nqueries, rank_fraction)
    @printf("max |E_RB-E_ED|:  %.3e\n", max_energy_error)
    @printf("min fidelity:     %.12f\n", min_fidelity)
    @printf("max slope error:  %.3e\n", max_slope_error)
    @printf("exact scan:       %.6f s\n", exact_scan_seconds)
    @printf("RB train+online:  %.6f s\n", rbm.seconds + online_seconds)
    @printf("production speedup: %.2fx\n", production_speedup)
    @printf("validation-inclusive speedup: %.2fx\n", validation_inclusive_speedup)
    @printf("setup-inclusive speedup: %.2fx\n", setup_inclusive_speedup)
    println("decision=$(summary["decision"]["overall"])")
    println("summary=$summary_path")
    return summary
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main_quick()
