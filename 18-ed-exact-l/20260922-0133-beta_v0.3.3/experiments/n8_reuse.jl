using FuzzySphereCore, LinearAlgebra

"""
    exercise_reuse(family, training, holdouts; nev=3, snapshot_nev=6,
                   tol=1e-8, atol=1e-7, guard=1, drop_tol=1e-10, kwargs...)

Exercise cached snapshot solves, affine reduction and independent holdout solves.
Return numerical states/cache/basis plus a serializable `measurement` dictionary.
No files are written. Each elapsed time is a single functional-run observation,
including any first-call compilation, not a warmed performance benchmark.

Holdouts must differ from training points. One extra exact state diagnoses the
requested window boundary by default; the caller must extend windows that split
physical multiplets. No irrep grouping is inferred: use returned StateSets with
`track_subspaces(reference,current,matched_groups)` only after supplying the
physical correspondence. Principal overlaps here compare spaces without rotating
or relabeling eigenstates.
"""
function exercise_reuse(family, training, holdouts; nev=3, snapshot_nev=6,
                        tol=1e-8, atol=1e-7, guard=1, drop_tol=1e-10,
                        solve_exact=lowest_states, solve_cached! = cached_lowest!, kwargs...)
    train, validation = collect(training), collect(holdouts)
    isempty(train) && throw(ArgumentError("at least one training point is required"))
    isempty(validation) && throw(ArgumentError("at least one independent holdout is required"))
    any(t -> any(h -> isequal(t,h), validation), train) &&
        throw(ArgumentError("holdouts must not overlap the training points"))
    n = size(first(family.terms),1)
    guard >= 1 && 1 <= nev < nev+guard <= n ||
        throw(ArgumentError("requested states plus positive guard must fit the space"))
    snapshots_count = min(snapshot_nev,n)
    snapshots_count >= nev || throw(ArgumentError("snapshot_nev must be at least nev"))
    cache = SpectrumCache(family)
    training_states = StateSet[]
    training_seconds, cache_hit_seconds = Float64[], Float64[]
    reused = Bool[]
    for theta in train
        elapsed = @elapsed state = solve_cached!(cache,theta;
            nev=snapshots_count,tol,atol,kwargs...)
        push!(training_states,state)
        push!(training_seconds,elapsed)
        elapsed = @elapsed again = solve_cached!(cache,theta;
            nev=snapshots_count,tol,atol,kwargs...)
        # A new solve constructs a new StateSet. Identity checks actual reuse,
        # rather than merely comparing two numerically equal energy lists.
        push!(reused,again === state)
        push!(cache_hit_seconds,elapsed)
    end
    all(reused) || error("completed cached training requests did not reuse their StateSets")
    reduction_seconds = @elapsed basis = reduced_basis(family,training_states;drop_tol)
    exact_states, approximation_states = StateSet[], StateSet[]
    point_measurements = Dict{String,Any}[]
    for theta in validation
        # Direct solve outside the training cache: this is independent validation.
        exact_seconds = @elapsed exact = solve_exact(at(family,theta);
            nev=nev+guard,tol,atol,kwargs...)
        reduced_seconds = @elapsed approximation = reduced_states(basis,theta;nev)
        overlaps = svdvals(exact.V[:,1:nev]' * approximation.V)
        push!(exact_states,exact)
        push!(approximation_states,approximation)
        push!(point_measurements,Dict{String,Any}(
            "parameter"=>string(theta),
            "exact_energies"=>exact.E, "reduced_energies"=>approximation.E,
            "energy_errors_absolute"=>abs.(approximation.E-exact.E[1:nev]),
            "max_energy_error_absolute"=>maximum(abs.(approximation.E-exact.E[1:nev])),
            "reduced_residuals_absolute"=>approximation.info.absolute_residuals,
            "reduced_residuals_relative"=>approximation.residuals,
            "exact_residuals_absolute"=>exact.info.absolute_residuals,
            "principal_overlaps"=>overlaps, "subspace_fidelity"=>minimum(abs2,overlaps),
            "exact_boundary_gap"=>exact.E[nev+1]-exact.E[nev],
            "exact_seconds"=>exact_seconds, "reduced_seconds"=>reduced_seconds))
    end
    measurement = Dict{String,Any}(
        "dimension"=>n, "reduced_rank"=>size(basis.Q,2),
        "full_rank"=>size(basis.Q,2)==n, "nev"=>nev,
        "snapshot_nev"=>snapshots_count, "guard"=>guard,
        "tol"=>tol, "atol"=>atol, "training_parameters"=>string.(train),
        "training_ed_seconds"=>training_seconds, "cache_hit_seconds"=>cache_hit_seconds,
        "cache_object_reused"=>reused, "reduction_seconds"=>reduction_seconds,
        "offline_seconds"=>sum(training_seconds)+reduction_seconds,
        "holdouts"=>point_measurements,
        "timing_scope"=>"Single elapsed observations, including possible compilation; exact holdout requests include guards and reduced requests do not, so these timings are not matched-query speedups.",
        "physics_scope"=>"Fixed supplied space only. A small boundary gap may split a physical multiplet; no irrep grouping or rotations inferred. Full residuals do not certify missing low branches, target windows, K/OPE normalization or finite-size convergence.")
    (;cache,basis,training_states,exact_states,reduced_states=approximation_states,
      training=train,holdouts=validation,measurement)
end

# Inclusion only defines the helper. Direct execution also performs no ED.
if abspath(PROGRAM_FILE) == @__FILE__
    println("Include this file and call exercise_reuse with a prepared affine family and disjoint training/holdout points.")
end
