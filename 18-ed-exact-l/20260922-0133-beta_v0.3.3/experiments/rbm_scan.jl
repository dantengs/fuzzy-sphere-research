using FuzzySphereCore, SO5DQCP
using LinearAlgebra, TOML, Dates

# Three warmed repetitions are intentionally modest: this is a small scientific
# experiment, not a claim about production-size performance.
function timed_repetitions(f; repeats=3)
    repeats >= 3 || throw(ArgumentError("use at least three timing repetitions"))
    f()
    samples = Float64[]
    for _ in 1:repeats
        push!(samples, @elapsed f())
    end
    ordered = sort(samples)
    middle = length(ordered) ÷ 2
    median = isodd(length(ordered)) ? ordered[middle+1] : (ordered[middle]+ordered[middle+1])/2
    (; samples, median)
end

function rb_experiment(family, training, holdouts; nev=2, snapshot_nev=4,
                       tol=1e-10, repeats=3, method=:auto)
    n = size(first(family.terms), 1)
    1 <= nev < n || throw(ArgumentError("need at least one guard state"))
    snapshot_nev = min(snapshot_nev, n)
    solve(t; count=nev) = lowest_states(at(family, t); nev=count, tol, method)
    build() = reduced_basis(family, [solve(t; count=snapshot_nev) for t in training])
    rb = build()
    offline = timed_repetitions(build; repeats)
    exact_times = timed_repetitions(() -> [solve(t) for t in holdouts]; repeats)
    rb_times = timed_repetitions(() -> [reduced_states(rb,t;nev) for t in holdouts]; repeats)
    energy_errors = Float64[]
    residuals = Float64[]
    fidelities = Float64[]
    boundary_gaps = Float64[]
    for t in holdouts
        exact = solve(t; count=nev+1)
        approximation = reduced_states(rb,t;nev)
        push!(energy_errors, maximum(abs.(approximation.E-exact.E[1:nev])))
        push!(residuals, maximum(approximation.info.absolute_residuals))
        push!(fidelities, minimum(abs2, svdvals(exact.V[:,1:nev]'*approximation.V)))
        push!(boundary_gaps, exact.E[nev+1]-exact.E[nev])
    end
    exact_per_point = exact_times.median/length(holdouts)
    rb_per_point = rb_times.median/length(holdouts)
    saving = exact_per_point-rb_per_point
    # Strings represent absent break-even instead of unsupported TOML nulls.
    break_even = saving > 0 ? ceil(Int, offline.median/saving) : "no measured break-even"
    Dict(
        "dimension"=>n, "rank"=>size(rb.Q,2), "full_rank"=>size(rb.Q,2)==n,
        "nev"=>nev, "snapshot_nev"=>snapshot_nev, "solver_method"=>string(method),
        "solver_tol"=>tol, "training_parameters"=>string.(training),
        "holdout_parameters"=>string.(holdouts),
        "energy_error_absolute"=>energy_errors,
        "ritz_residual_absolute"=>residuals,
        "lowest_subspace_fidelity"=>fidelities,
        "exact_boundary_gap"=>boundary_gaps,
        "offline_seconds"=>offline.median, "offline_repetitions"=>offline.samples,
        "exact_scan_seconds"=>exact_times.median, "exact_scan_repetitions"=>exact_times.samples,
        "rb_scan_seconds"=>rb_times.median, "rb_scan_repetitions"=>rb_times.samples,
        "exact_seconds_per_point"=>exact_per_point, "rb_seconds_per_point"=>rb_per_point,
        "query_speed_ratio"=>exact_per_point/rb_per_point,
        "break_even_additional_queries"=>break_even,
        "cost_scope"=>"Offline includes all snapshot solves and projection; online includes full residuals and full vectors. Common family assembly excluded from both routes.",
        "physics_scope"=>"Fixed sector and lowest nev states only. Fidelity at an unresolved boundary degeneracy is basis-dependent. No K/OPE target-window, finite-size, or production-speed conclusion.")
end

function run_rbm_scan(; models=("dqcp","o5"), output=joinpath(@__DIR__,"..","results","rbm_scan.toml"))
    BLAS.set_num_threads(1)
    results = Dict{String,Any}("created_at"=>string(now()),
        "julia_version"=>string(VERSION), "julia_threads"=>Threads.nthreads(),
        "blas_threads"=>BLAS.get_num_threads(), "repeats"=>3, "timing_summary"=>"median")
    if "dqcp" in models
        println("Preparing DQCP N=6 compact L=0, q1=q2=0")
        family = SO5DQCP.affine_family(SO5DQCP.build_sector(6);compact=true)
        training = -0.915 .+ [-0.01, 0.0, 0.01]
        holdouts = -0.915 .+ [-0.0075, -0.0025, 0.0035, 0.0075]
        results["dqcp"] = rb_experiment(family,training,holdouts)
        results["dqcp"]["expected_absolute_residual_scale"] = 1e-8
        println("DQCP rank=",results["dqcp"]["rank"],"/",results["dqcp"]["dimension"],
                "; worst energy error=",maximum(results["dqcp"]["energy_error_absolute"]))
    end
    if "o5" in models
        # Load the native dependency only for the model that needs it.
        @eval using O5Vector
        println("Preparing O5 N=4, q1=q2=0, parity=0, Ry=+1")
        prepared = Base.invokelatest(O5Vector.prepare,4)
        # World-age barrier covers definitions loaded by the optional model.
        training = [(U1=.197+u,h1=-.0985+h) for (u,h) in
                    ((-.005,-.005),(-.005,.005),(.005,-.005),(.005,.005))]
        holdouts = [(U1=.197+u,h1=-.0985+h) for (u,h) in
                    ((-.003,.001),(.001,-.003),(.003,.002),(-.001,-.002))]
        # Two states cut the first excited doublet in this sector; retain three.
        results["o5"] = Base.invokelatest(rb_experiment,prepared.family,training,holdouts;nev=3)
        results["o5"]["expected_absolute_residual_scale"] = 1e-10
        println("O5 rank=",results["o5"]["rank"],"/",results["o5"]["dimension"],
                "; worst energy error=",maximum(results["o5"]["energy_error_absolute"]))
    end
    mkpath(dirname(output))
    open(output,"w") do io
        TOML.print(io,results;sorted=true)
    end
    println("Saved ",abspath(output))
    results
end

if abspath(PROGRAM_FILE) == @__FILE__
    models = isempty(ARGS) ? ("dqcp","o5") : Tuple(ARGS)
    all(m -> m in ("dqcp","o5"),models) || error("arguments must be dqcp and/or o5")
    run_rbm_scan(;models)
end
