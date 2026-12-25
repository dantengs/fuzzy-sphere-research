using SO5DQCP, FuzzySphereCore, LinearAlgebra, Printf, Dates, TOML, SHA, Serialization

const RUNNER_CHECKPOINT_SCHEMA = 3
const RUNNER_SUPPORTED_METHODS = SO5DQCP.DQCP_SUPPORTED_SOLVER_METHODS
const RUNNER_MAX_CHECKPOINT_BYTES = 8 * 1024^3

function summary_line(io, key, value)
    line = "$key = $value"
    if io !== nothing && isopen(io)
        println(io, line)
        flush(io)
    end
    println(stdout, line)
    flush(stdout)
    return nothing
end

function record_memory_summary!(io, prefix::String; measurements=memory_measurements())
    for name in (:current_rss, :peak_rss, :julia_heap)
        measurement = getproperty(measurements, name)
        value = measurement.available ? measurement.value : toml_string("unavailable")
        stem = "$(prefix)_$(name)"
        summary_line(io, "$(stem)_bytes", value)
        summary_line(io, "$(stem)_unit", toml_string(measurement.unit))
        summary_line(io, "$(stem)_kind", toml_string(String(measurement.kind)))
        summary_line(io, "$(stem)_source", toml_string(measurement.source))
        summary_line(io, "$(stem)_available", measurement.available ? "true" : "false")
    end
    rss = measurements.current_rss
    rss_gib = rss.available ? Float64(rss.value) / (1024.0^3) : toml_string("unavailable")
    summary_line(io, "$(prefix)_rss_gib", rss_gib)
    return measurements
end

toml_string(value) = repr(String(value))

function _dqcp_transition_table_estimate(tower, channels, pandya)
    inputs = Dict{Any,Any}()
    for channel in channels, state in (SO5DQCP.cluster13(channel), SO5DQCP.cluster24(channel))
        inputs[SO5DQCP.cluster_key(state)] = state
    end
    matrix_elements = Ref(Int128(0))
    matrix_count = Ref(Int128(0))
    function count_matrix(rows::Integer, columns::Integer)
        rows >= 0 && columns >= 0 || throw(ArgumentError("negative transition matrix dimension"))
        matrix_elements[] = Base.Checked.checked_add(matrix_elements[],
            Base.Checked.checked_mul(Int128(rows), Int128(columns)))
        matrix_count[] = Base.Checked.checked_add(matrix_count[], 1)
        nothing
    end
    for input in values(inputs)
        ma = SO5DQCP.multiplets(tower, input.na)
        mb = SO5DQCP.multiplets(tower, input.nb)
        input_dim = input.ma * input.mb
        for (Ja, ma_out) in ma, (Jb, mb_out) in mb
            SO5DQCP.triangle(Ja, Jb, input.Jc) || continue
            count_matrix(ma_out * mb_out, input_dim)
        end
        for _ in keys(pandya)
            for (Ja, ma_out) in ma, _ in abs(Ja - input.Jb):2:Ja + input.Jb
                count_matrix(ma_out * input.mb, input_dim)
            end
            for (Jb, mb_out) in mb, _ in abs(input.Ja - Jb):2:input.Ja + Jb
                count_matrix(input.ma * mb_out, input_dim)
            end
        end
        if input.na < tower.N && input.nb < tower.N
            ma_out = SO5DQCP.multiplets(tower, input.na + 1)
            mb_out = SO5DQCP.multiplets(tower, input.nb + 1)
            for (Ja, a) in ma_out, (Jb, b) in mb_out, _ in abs(Ja - Jb):2:Ja + Jb
                count_matrix(a * b, input_dim)
            end
        end
        if input.na > 0 && input.nb > 0
            ma_out = SO5DQCP.multiplets(tower, input.na - 1)
            mb_out = SO5DQCP.multiplets(tower, input.nb - 1)
            for (Ja, a) in ma_out, (Jb, b) in mb_out, _ in abs(Ja - Jb):2:Ja + Jb
                count_matrix(a * b, input_dim)
            end
        end
    end
    payload = Base.Checked.checked_mul(matrix_elements[], Int128(sizeof(Float64)))
    # Include per-matrix object/table bookkeeping; the array payload is the
    # dominant part and is counted separately from canonical block matrices.
    overhead = Base.Checked.checked_mul(matrix_count[], Int128(256))
    total = Base.Checked.checked_add(payload, overhead)
    total <= typemax(Int) || throw(ArgumentError("transition-table estimate exceeds addressable Int bytes"))
    Int(total)
end

function _dqcp_canonical_block_estimate(layouts, groups, pandya_count)
    entries = Int128(0)
    layout_values = collect(values(layouts))
    for output in layout_values, input in layout_values
        ona, onb = output.key[1], output.key[2]
        ina, inb = input.key[1], input.key[2]
        multiplicity = if ona == ina && onb == inb
            1 + 2 * pandya_count
        elseif ona == ina + 1 && onb == inb + 1
            1
        elseif ona == ina - 1 && onb == inb - 1
            1
        else
            0
        end
        multiplicity == 0 && continue
        pair_elements = Base.Checked.checked_mul(Int128(output.dim), Int128(input.dim))
        entries = Base.Checked.checked_add(entries,
            Base.Checked.checked_mul(pair_elements, Int128(multiplicity)))
    end
    payload = Base.Checked.checked_mul(entries, Int128(sizeof(Float64)))

    identity_dims = Set{Int}()
    for group in groups
        push!(identity_dims, group.dim13)
        push!(identity_dims, group.dim24)
    end
    identity_elements = sum((Base.Checked.checked_mul(Int128(n), Int128(n))
                             for n in identity_dims); init=Int128(0))
    payload = Base.Checked.checked_add(payload,
        Base.Checked.checked_mul(identity_elements, Int128(sizeof(Float64))))

    group_count = Int128(length(groups))
    lambda_count = Int128(pandya_count)
    candidate_specs = Base.Checked.checked_mul(group_count,
        Base.Checked.checked_add(Int128(4), Base.Checked.checked_mul(group_count,
            Base.Checked.checked_add(Int128(1), Base.Checked.checked_mul(Int128(4), lambda_count)))))
    payload = Base.Checked.checked_add(payload,
        Base.Checked.checked_mul(candidate_specs, Int128(128)))
    payload <= typemax(Int) || throw(ArgumentError("canonical-block estimate exceeds addressable Int bytes"))
    Int(payload)
end

function _dqcp_build_resource_model(N, two_L, q1, q2)
    2 <= N <= 15 || throw(ArgumentError("N must be in 2:15 for Int Fock bits"))
    two_L >= 0 && iseven(two_L) ||
        throw(ArgumentError("half-filled four-flavour sectors require nonnegative integer L (even two_L)"))
    tower = SO5DQCP.Tower(N)
    channels, dimension = SO5DQCP.four_channels(tower, two_L, q1, q2)
    dimension > 0 || throw(ArgumentError("cannot estimate an empty DQCP sector"))
    pandya, _ = SO5DQCP.pandya_coefficients(N, 2 * (N - 1))
    layouts = SO5DQCP.build_cluster_layouts(channels)
    groups, _ = SO5DQCP.build_coupled_groups(channels, layouts)
    metadata_bytes_wide = Base.Checked.checked_add(Int128(Base.summarysize(channels)),
        Base.Checked.checked_add(Int128(Base.summarysize(layouts)), Int128(Base.summarysize(groups))))
    metadata_bytes_wide <= typemax(Int) ||
        throw(ArgumentError("sector metadata estimate exceeds addressable Int bytes"))
    metadata_bytes = Int(metadata_bytes_wide)
    transition_bytes = _dqcp_transition_table_estimate(tower, channels, pandya)
    canonical_bytes = _dqcp_canonical_block_estimate(layouts, groups, length(pandya))
    n4 = Int128(N)^4
    pandya_work_elements = Base.Checked.checked_mul(n4, Int128(N + 2))
    pandya_work_elements = Base.Checked.checked_add(pandya_work_elements,
        Base.Checked.checked_mul(Int128(2 * max(1, Threads.nthreads())), Int128(N)^2))
    pandya_work_bytes = Base.Checked.checked_mul(pandya_work_elements, Int128(sizeof(Float64)))
    pandya_work_bytes <= typemax(Int) ||
        throw(ArgumentError("Pandya working-array estimate exceeds addressable Int bytes"))
    # Preflight metadata remains live while build_block_lazy_sector creates its
    # own channel/layout/group descriptors. Count that second set and the
    # builder's transient table/spec storage explicitly.
    builder_bytes = Base.Checked.checked_add(Int128(metadata_bytes),
        Base.Checked.checked_add(Int128(transition_bytes),
            Base.Checked.checked_add(Int128(canonical_bytes), pandya_work_bytes)))
    builder_bytes = Base.Checked.checked_add(builder_bytes, Int128(transition_bytes))
    builder_bytes <= typemax(Int) || throw(ArgumentError("sector-build estimate exceeds addressable Int bytes"))
    doubled_transition_bytes = Base.Checked.checked_mul(Int128(2), Int128(transition_bytes))
    doubled_transition_bytes <= typemax(Int) ||
        throw(ArgumentError("transition-table allowance exceeds addressable Int bytes"))
    components = ["builder_channels_layouts_and_task_specs" => metadata_bytes,
                  "builder_transition_tables_and_tower_cache_allowance" => Int(doubled_transition_bytes),
                  "builder_canonical_blocks_and_owner_matrices" => canonical_bytes,
                  "builder_pandya_working_arrays" => Int(pandya_work_bytes)]
    (; tower, dimension, channels, layouts, groups, components,
       estimate_bytes=Int(builder_bytes))
end

function _dqcp_solver_resource_components(sector, nev::Int)
    owners = [Set{Tuple{Int,Int}}() for _ in sector.groups]
    transpose_elements = Ref(Int128(0))
    contraction_count = Ref(Int128(0))
    function add_shape!(owner, rows, columns)
        1 <= owner <= length(owners) || throw(ArgumentError("invalid block-action owner in memory model"))
        push!(owners[owner], (rows, columns))
        contraction_count[] = Base.Checked.checked_add(contraction_count[], 1)
    end
    for task in sector.hden_tasks
        add_shape!(task.out_group, size(task.R24, 1), size(task.R13, 2))
    end
    for task in sector.hpair_base_tasks
        add_shape!(task.out_group, size(task.R24, 1), size(task.R13, 2))
    end
    for task in sector.transfer_forward_tasks
        add_shape!(task.out_group, size(task.R24, 1), size(task.R13, 2))
        add_shape!(task.in_group, size(task.R24, 2), size(task.R13, 1))
        transpose_elements[] = Base.Checked.checked_add(transpose_elements[],
            Int128(length(task.R24)) + Int128(length(task.R13)))
    end
    scratch_elements = sum((Int128(rows) * columns for owner in owners for (rows, columns) in owner);
                           init=Int128(0))
    action_elements = Base.Checked.checked_add(Int128(2) * sector.dim, scratch_elements)
    action_elements = Base.Checked.checked_add(action_elements, transpose_elements[])
    action_bytes = Base.Checked.checked_add(
        Base.Checked.checked_mul(action_elements, Int128(sizeof(Float64))),
        Base.Checked.checked_mul(contraction_count[], Int128(192)))

    width_request = max(4, Base.Checked.checked_add(nev, 2))
    capacity = min(sector.dim, Base.Checked.checked_add(72, width_request))
    # Q/AQ, candidate and residual blocks, full-space Casimir work, and
    # projected dense matrices are all bounded by the requested Krylov width.
    solver_elements = Base.Checked.checked_add(
        Base.Checked.checked_mul(Base.Checked.checked_mul(Int128(16), Int128(sector.dim)), Int128(capacity)),
        Base.Checked.checked_mul(Int128(64), Base.Checked.checked_mul(Int128(capacity), Int128(capacity))))
    solver_bytes = Base.Checked.checked_mul(solver_elements, Int128(sizeof(Float64)))
    action_bytes <= typemax(Int) && solver_bytes <= typemax(Int) ||
        throw(ArgumentError("pre-solve estimate exceeds addressable Int bytes"))
    ["hamiltonian_action_and_concurrent_scratch" => Int(action_bytes),
     "krylov_max_states_and_block_width" => Int(solver_bytes)]
end

function _record_resource_admission!(io, decision)
    prefix = "resource_$(decision.stage)"
    for (name, value) in (("estimate_bytes", decision.estimate_bytes),
                          ("request_bytes", decision.requested_bytes),
                          ("granted_bytes", decision.granted_bytes),
                          ("allocation_limit_bytes", decision.allocation_limit_bytes),
                          ("budget_bytes", decision.budget_bytes),
                          ("baseline_rss_bytes", decision.baseline_rss_bytes),
                          ("array_bytes", decision.array_bytes),
                          ("safety_margin_bytes", decision.safety_margin_bytes))
        summary_line(io, "$(prefix)_$(name)", isnothing(value) ? toml_string("unavailable") : value)
    end
    summary_line(io, "$(prefix)_status", toml_string(String(decision.status)))
    summary_line(io, "$(prefix)_reason", toml_string(decision.reason))
    summary_line(io, "$(prefix)_baseline_source", toml_string(decision.baseline_source))
    summary_line(io, "$(prefix)_request_source", toml_string(decision.request_source))
    summary_line(io, "$(prefix)_grant_source", toml_string(decision.grant_source))
    summary_line(io, "$(prefix)_claim_scope", toml_string(decision.claim_scope))
    for (name, value) in decision.array_components
        key = replace(name, r"[^A-Za-z0-9_]" => "_")
        summary_line(io, "$(prefix)_$(key)_bytes", value)
    end
    @info "[RESOURCE_ADMISSION]" stage=decision.stage estimate_bytes=decision.estimate_bytes request_bytes=decision.requested_bytes granted_bytes=decision.granted_bytes status=decision.status reason=decision.reason
    decision
end

function _admit_dqcp_stage!(io, stage::AbstractString, components; model_complete::Bool=true)
    decision = admit_slurm_memory(stage, components; model_complete)
    _record_resource_admission!(io, decision)
    decision.admitted || throw(ArgumentError("$stage resource admission rejected: $(decision.reason)"))
    decision
end

function _reject_unmodelled_dqcp_stage!(io, stage::AbstractString, err)
    decision = admit_slurm_memory(stage, Pair{String,Int}[]; model_complete=false)
    _record_resource_admission!(io, decision)
    summary_line(io, "resource_$(stage)_model_error", toml_string(sprint(showerror, err)))
    throw(ArgumentError("$stage resource model is incomplete; refusing to allocate the sector: $(sprint(showerror, err))"))
end

function _source_fingerprint()
    root = normpath(joinpath(@__DIR__, ".."))
    selected = String[]
    for top in ("packages", "models")
        base = joinpath(root, top)
        isdir(base) || continue
        for (dir, dirs, files) in walkdir(base)
            sort!(dirs)
            for name in files
                if endswith(name, ".jl") || name == "Project.toml"
                    push!(selected, joinpath(dir, name))
                end
            end
        end
    end
    append!(selected, (joinpath(root, "Project.toml"), joinpath(root, "Manifest.toml"),
                       joinpath(root, "experiments", "run_dqcp_sector.jl")))
    sort!(unique!(selected))
    buffer = IOBuffer()
    for path in selected
        isfile(path) || continue
        rel = replace(relpath(path, root), '\\' => '/')
        write(buffer, codeunits(rel))
        write(buffer, UInt8(0))
        write(buffer, read(path))
        write(buffer, UInt8(0))
    end
    return bytes2hex(sha256(take!(buffer)))
end

function _git_commit()
    root = normpath(joinpath(@__DIR__, ".."))
    try
        return strip(read(Cmd(["git", "-C", root, "rev-parse", "HEAD"]), String))
    catch
        return "unavailable"
    end
end

function _package_version(project_path::String)
    try
        return String(get(TOML.parsefile(project_path), "version", "unknown"))
    catch
        return "unknown"
    end
end

function _request_identity(N, two_L, q1, q2, u1, v1, target_casimir, nev, tol, method)
    root = normpath(joinpath(@__DIR__, ".."))
    orthogonality_tol = max(tol, 100 * eps(Float64) * max(1, nev))
    return Dict{String,Any}(
        "model" => "SO5DQCP",
        "N" => N,
        "two_L" => two_L,
        "q1" => q1,
        "q2" => q2,
        "u1" => u1,
        "v1" => v1,
        "target_casimir" => target_casimir,
        "nev" => nev,
        "tol" => tol,
        "tol_null" => 0.05,
        "tol_casimir" => tol,
        "orthogonality_tol" => orthogonality_tol,
        "method" => String(method),
        "source_fingerprint" => _source_fingerprint(),
        "git_commit" => _git_commit(),
        "julia_version" => string(VERSION),
        "solver_version" => _package_version(joinpath(root, "packages", "FuzzySphereCore", "Project.toml")),
        "model_version" => _package_version(joinpath(root, "models", "SO5DQCP", "Project.toml")),
        "basis_version" => "dqcp-block-lazy-v1",
        "normalization" => "euclidean-orthonormal",
        "scalar_type" => "Float64"
    )
end

_symbol_status(value) = value isa Symbol ? String(value) : value isa AbstractString ? String(value) : "missing"

"""Validate a solver result without reconstructing status from expectation values."""
function validate_solver_result(sol; sector_dim::Int, nev::Int, tol::Float64, tol_casimir::Float64)
    reasons = String[]
    required = (:values, :vectors, :residuals, :c2_dev, :casimir_residuals,
                :status, :representation_status, :window_status, :window_complete,
                :window_evidence)
    for name in required
        hasproperty(sol, name) || push!(reasons, "solver result is missing .$name")
    end
    isempty(reasons) || return (; passed=false, reasons, solver_status="missing",
        representation_status="missing", window_status="missing", window_complete=false,
        window_evidence_grade="missing",
        numerical_passed=false, representation_passed=false, window_passed=false,
        max_residual=Inf, max_casimir_residual=Inf, max_c2_dev=Inf,
        values=Float64[], vectors=zeros(Float64, 0, 0), residuals=Float64[],
        c2_dev=Float64[], casimir_residuals=Float64[])

    solver_status = _symbol_status(sol.status)
    representation_status = _symbol_status(sol.representation_status)
    window_status = _symbol_status(sol.window_status)
    window_evidence_grade = hasproperty(sol.window_evidence, :grade) ?
        _symbol_status(sol.window_evidence.grade) : "missing"
    window_complete = sol.window_complete === true
    solver_status == "converged" || push!(reasons, "solver status is $solver_status, expected converged")
    representation_status == "verified" || push!(reasons, "representation status is $representation_status, expected verified")
    window_status == "complete" || push!(reasons, "window status is $window_status, expected complete")
    window_evidence_grade == "exhaustive_full_space" ||
        push!(reasons, "window evidence grade is $window_evidence_grade, expected exhaustive_full_space")
    window_complete || push!(reasons, "window_complete is not true")
    numerical_passed = false
    representation_passed = false
    window_passed = window_status == "complete" && window_complete &&
                    window_evidence_grade == "exhaustive_full_space"

    values = sol.values
    vectors = sol.vectors
    residuals = sol.residuals
    c2_dev = sol.c2_dev
    casimir_residuals = sol.casimir_residuals
    arrays_have_expected_shapes = values isa AbstractVector && vectors isa AbstractMatrix &&
        residuals isa AbstractVector && c2_dev isa AbstractVector && casimir_residuals isa AbstractVector
    if !arrays_have_expected_shapes
        values isa AbstractVector || push!(reasons, "values is not a vector")
        vectors isa AbstractMatrix || push!(reasons, "vectors is not a matrix")
        residuals isa AbstractVector || push!(reasons, "residuals is not a vector")
        c2_dev isa AbstractVector || push!(reasons, "c2_dev is not a vector")
        casimir_residuals isa AbstractVector || push!(reasons, "casimir_residuals is not a vector")
        return (; passed=false, reasons, solver_status, representation_status, window_status,
            window_evidence_grade, window_complete, numerical_passed, representation_passed, window_passed,
            max_residual=Inf, max_casimir_residual=Inf, max_c2_dev=Inf,
            values=values isa AbstractVector ? values : Float64[],
            vectors=vectors isa AbstractMatrix ? vectors : zeros(Float64, 0, 0),
            residuals=residuals isa AbstractVector ? residuals : Float64[],
            c2_dev=c2_dev isa AbstractVector ? c2_dev : Float64[],
            casimir_residuals=casimir_residuals isa AbstractVector ? casimir_residuals : Float64[])
    end
    all(x -> x isa Real && isfinite(x), values) || push!(reasons, "values contain non-real or non-finite entries")
    all(x -> x isa Real && isfinite(x), residuals) || push!(reasons, "residuals contain non-real or non-finite entries")
    all(x -> x isa Real && isfinite(x), c2_dev) || push!(reasons, "c2_dev contains non-real or non-finite entries")
    all(x -> x isa Real && isfinite(x), casimir_residuals) || push!(reasons, "Casimir residuals contain non-real or non-finite entries")
    all(x -> x isa Real && x >= 0, residuals) || push!(reasons, "residuals must be nonnegative")
    all(x -> x isa Real && x >= 0, c2_dev) || push!(reasons, "c2_dev diagnostics must be nonnegative")
    all(x -> x isa Real && x >= 0, casimir_residuals) || push!(reasons, "Casimir residuals must be nonnegative")
    if vectors isa AbstractMatrix
        all(x -> x isa Real && isfinite(x), vectors) || push!(reasons, "vectors contain non-real or non-finite entries")
    end

    if values isa AbstractVector && vectors isa AbstractMatrix && residuals isa AbstractVector &&
       c2_dev isa AbstractVector && casimir_residuals isa AbstractVector
        k = length(values)
        k >= nev || push!(reasons, "solver returned $k states; requested $nev")
        length(residuals) == k || push!(reasons, "residual count does not match values")
        length(c2_dev) == k || push!(reasons, "c2_dev count does not match values")
        length(casimir_residuals) == k || push!(reasons, "Casimir residual count does not match values")
        size(vectors) == (sector_dim, k) || push!(reasons, "vector matrix shape $(size(vectors)) does not match ($sector_dim, $k)")
        for array in (values, residuals, c2_dev, casimir_residuals, vectors)
            eltype(array) === Float64 || push!(reasons, "result scalar type $(eltype(array)) is not the requested Float64")
        end
        shape_ok = k >= nev && length(residuals) == k && length(c2_dev) == k &&
            length(casimir_residuals) == k && size(vectors) == (sector_dim, k)
        scalar_ok = all(eltype(array) === Float64 for array in (values, residuals, c2_dev, casimir_residuals, vectors))
        finite_real_ok = all(x -> x isa Real && isfinite(x), values) &&
            all(x -> x isa Real && isfinite(x), residuals) &&
            all(x -> x isa Real && isfinite(x), c2_dev) &&
            all(x -> x isa Real && isfinite(x), casimir_residuals) &&
            all(x -> x isa Real && isfinite(x), vectors)
        if shape_ok && scalar_ok && finite_real_ok && k > 0
            residuals_ok = all(r -> r >= 0 && r <= tol, residuals)
            casimir_ok = all(r -> r >= 0 && r <= tol_casimir, casimir_residuals)
            diagnostics_nonnegative = all(r -> r >= 0, c2_dev)
            orth_tol = max(tol, 100 * eps(Float64) * max(1, nev))
            normalized = all(j -> abs(norm(view(vectors, :, j)) - 1) <= orth_tol, axes(vectors, 2))
            gram_defect = norm(vectors' * vectors - I, Inf)
            orthogonal = isfinite(gram_defect) && gram_defect <= orth_tol
            numerical_passed = solver_status == "converged" && residuals_ok
            representation_passed = representation_status == "verified" && casimir_ok &&
                diagnostics_nonnegative && normalized && orthogonal
            numerical_passed || push!(reasons, "solver convergence or requested Hamiltonian residual gate failed")
            representation_passed || push!(reasons, "representation, full Casimir residual, normalization, or orthogonality gate failed")
        else
            push!(reasons, "result shape, scalar type, or finite-value validation failed")
        end
    end

    max_residual = !isempty(residuals) && all(x -> x isa Real && isfinite(x), residuals) ? maximum(residuals) : Inf
    max_casimir_residual = !isempty(casimir_residuals) && all(x -> x isa Real && isfinite(x), casimir_residuals) ? maximum(casimir_residuals) : Inf
    max_c2_dev = !isempty(c2_dev) && all(x -> x isa Real && isfinite(x), c2_dev) ? maximum(c2_dev) : Inf
    return (; passed=isempty(reasons) && numerical_passed && representation_passed && window_passed,
            reasons, solver_status, representation_status, window_status,
            window_evidence_grade, window_complete,
            numerical_passed, representation_passed, window_passed,
            max_residual, max_casimir_residual, max_c2_dev,
            values, vectors, residuals, c2_dev, casimir_residuals)
end

function _write_bytes_atomically(path::String, bytes::Vector{UInt8}; refuse_existing::Bool=true)
    dir = dirname(path)
    mkpath(dir)
    refuse_existing && isfile(path) && throw(ArgumentError("refusing to overwrite existing checkpoint payload: $path"))
    tmp = path * ".tmp.$(getpid()).$(time_ns())"
    try
        open(tmp, "w") do io
            write(io, bytes)
            flush(io)
        end
        if isfile(path) && !refuse_existing
            rm(tmp; force=true)
            return path
        end
        mv(tmp, path; force=false)
    catch
        isfile(tmp) && rm(tmp; force=true)
        rethrow()
    end
    return path
end

function _write_manifest_atomically(path::String, manifest::Dict{String,Any})
    isfile(path) && throw(ArgumentError("refusing to overwrite an existing checkpoint manifest: $path"))
    tmp = path * ".tmp.$(getpid()).$(time_ns())"
    try
        open(tmp, "w") do io
            TOML.print(io, manifest)
            flush(io)
        end
        mv(tmp, path; force=false)
    catch
        isfile(tmp) && rm(tmp; force=true)
        rethrow()
    end
    return path
end

function save_checkpoint_raw(path::String; values, vectors, residuals, c2_dev, casimir_residuals,
                             ed_seconds::Real, sector_dim::Int, request::AbstractDict,
                             solver_status, representation_status, window_status,
                             window_evidence_grade, window_complete::Bool)
    solver_status == :converged || throw(ArgumentError("only converged results may be checkpointed"))
    representation_status == :verified || throw(ArgumentError("only verified representations may be checkpointed"))
    window_status == :complete && window_complete || throw(ArgumentError("only complete windows may be checkpointed"))
    window_evidence_grade == :exhaustive_full_space ||
        throw(ArgumentError("only exhaustive full-space window evidence may be checkpointed"))
    payload = Dict{String,Any}(
        "values" => collect(values),
        "vectors" => Matrix(vectors),
        "residuals" => collect(residuals),
        "c2_dev" => collect(c2_dev),
        "casimir_residuals" => collect(casimir_residuals),
        "ed_seconds" => Float64(ed_seconds),
        "sector_dim" => sector_dim,
        "scalar_type" => string(eltype(vectors))
    )
    manifest = Dict{String,Any}(
        "schema_version" => RUNNER_CHECKPOINT_SCHEMA,
        "status" => "SUCCESS",
        "solver_status" => String(solver_status),
        "representation_status" => String(representation_status),
        "window_status" => String(window_status),
        "window_evidence_grade" => String(window_evidence_grade),
        "window_complete" => window_complete,
        "created_at" => string(Dates.now()),
        "request_fingerprint" => FuzzySphereCore.compute_fingerprint(request),
        "request" => Dict{String,Any}(string(k) => v for (k, v) in pairs(request)),
        "payload_shape" => Dict{String,Any}(
            "values" => length(payload["values"]),
            "vectors" => [size(payload["vectors"])...],
            "residuals" => length(payload["residuals"]),
            "c2_dev" => length(payload["c2_dev"]),
            "casimir_residuals" => length(payload["casimir_residuals"])
        ),
        "sector_dim" => sector_dim,
        "scalar_type" => payload["scalar_type"]
    )
    raw = IOBuffer()
    serialize(raw, payload)
    bytes = take!(raw)
    length(bytes) <= RUNNER_MAX_CHECKPOINT_BYTES || throw(ArgumentError("checkpoint payload exceeds the 8 GiB safety limit"))
    digest = bytes2hex(sha256(bytes))
    prefix = splitext(basename(path))[1]
    payload_name = "$prefix.$digest.payload.bin"
    payload_path = joinpath(dirname(path), payload_name)
    if isfile(payload_path)
        existing = read(payload_path)
        bytes2hex(sha256(existing)) == digest || throw(ArgumentError("content-addressed checkpoint payload is damaged: $payload_path"))
    else
        _write_bytes_atomically(payload_path, bytes)
    end
    manifest["payload_file"] = payload_name
    manifest["payload_sha256"] = digest
    manifest["payload_bytes"] = length(bytes)

    verified = Dict{String,Any}(
        "manifest" => manifest,
        "payload" => payload,
        "payload_verified" => true,
        "verified_payload_sha256" => digest,
        "verified_payload_bytes" => length(bytes)
    )
    FuzzySphereCore.verify_checkpoint_integrity(verified, request) ||
        throw(ArgumentError("refusing to commit a checkpoint that fails strict result validation"))

    _write_manifest_atomically(path, manifest)
    println("[CHECKPOINT] Verified schema-v$RUNNER_CHECKPOINT_SCHEMA result committed: $path")
    flush(stdout)
    return manifest
end

function _manifest_matches_request(manifest::AbstractDict, request::AbstractDict)
    get(manifest, "schema_version", nothing) == RUNNER_CHECKPOINT_SCHEMA ||
        throw(ArgumentError("unsupported or missing checkpoint schema_version"))
    get(manifest, "status", nothing) == "SUCCESS" ||
        throw(ArgumentError("checkpoint status is not SUCCESS"))
    get(manifest, "solver_status", nothing) == "converged" ||
        throw(ArgumentError("checkpoint solver status is not converged"))
    get(manifest, "representation_status", nothing) == "verified" ||
        throw(ArgumentError("checkpoint representation status is not verified"))
    get(manifest, "window_evidence_grade", nothing) == "exhaustive_full_space" ||
        throw(ArgumentError("checkpoint window evidence is not exhaustive full-space evidence"))
    get(manifest, "window_status", nothing) == "complete" && get(manifest, "window_complete", false) === true ||
        throw(ArgumentError("checkpoint window is not certified complete"))
    stored_request = get(manifest, "request", nothing)
    stored_request isa AbstractDict || throw(ArgumentError("checkpoint request identity is missing"))
    Set(keys(stored_request)) == Set(keys(request)) || throw(ArgumentError("checkpoint request fields differ"))
    FuzzySphereCore.compute_fingerprint(stored_request) == FuzzySphereCore.compute_fingerprint(request) ||
        throw(ArgumentError("checkpoint request fingerprint does not match this request"))
    get(manifest, "request_fingerprint", nothing) == FuzzySphereCore.compute_fingerprint(request) ||
        throw(ArgumentError("checkpoint request fingerprint is invalid"))
    return stored_request
end

function load_checkpoint_raw(path::String, request::AbstractDict)
    manifest = TOML.parsefile(path)
    _manifest_matches_request(manifest, request) # manifest/schema/request first
    payload_name = get(manifest, "payload_file", nothing)
    payload_name isa AbstractString && !isempty(payload_name) || throw(ArgumentError("checkpoint payload filename is missing"))
    (basename(payload_name) == payload_name && !occursin('/', payload_name) && !occursin('\\', payload_name)) ||
        throw(ArgumentError("checkpoint payload filename is not a safe local basename"))
    expected_hash = get(manifest, "payload_sha256", nothing)
    expected_hash isa AbstractString && occursin(r"^[0-9a-f]{64}$", expected_hash) ||
        throw(ArgumentError("checkpoint payload SHA256 is missing or malformed"))
    expected_size = get(manifest, "payload_bytes", nothing)
    expected_size isa Integer && 0 < expected_size <= RUNNER_MAX_CHECKPOINT_BYTES ||
        throw(ArgumentError("checkpoint payload byte count is invalid or exceeds the safety limit"))
    payload_path = joinpath(dirname(path), payload_name)
    isfile(payload_path) || throw(ArgumentError("checkpoint payload is missing: $payload_path"))
    filesize(payload_path) == expected_size || throw(ArgumentError("checkpoint payload size does not match its manifest"))
    bytes = read(payload_path)
    length(bytes) == expected_size || throw(ArgumentError("checkpoint payload was truncated while reading"))
    actual_hash = bytes2hex(sha256(bytes))
    actual_hash == expected_hash || throw(ArgumentError("checkpoint payload SHA256 mismatch"))
    payload = deserialize(IOBuffer(bytes))
    payload isa AbstractDict || throw(ArgumentError("checkpoint payload has an unsupported top-level type"))
    shape = get(manifest, "payload_shape", nothing)
    shape isa AbstractDict || throw(ArgumentError("checkpoint payload shape metadata is missing"))
    get(shape, "values", nothing) == length(get(payload, "values", ())) || throw(ArgumentError("checkpoint values length does not match manifest"))
    get(shape, "vectors", nothing) == collect(size(get(payload, "vectors", zeros(0, 0)))) || throw(ArgumentError("checkpoint vector shape does not match manifest"))
    get(shape, "residuals", nothing) == length(get(payload, "residuals", ())) || throw(ArgumentError("checkpoint residual length does not match manifest"))
    get(shape, "c2_dev", nothing) == length(get(payload, "c2_dev", ())) || throw(ArgumentError("checkpoint c2_dev length does not match manifest"))
    get(shape, "casimir_residuals", nothing) == length(get(payload, "casimir_residuals", ())) || throw(ArgumentError("checkpoint Casimir residual length does not match manifest"))
    get(manifest, "sector_dim", nothing) == get(payload, "sector_dim", nothing) || throw(ArgumentError("checkpoint sector dimension does not match manifest"))
    get(manifest, "scalar_type", nothing) == get(payload, "scalar_type", nothing) || throw(ArgumentError("checkpoint scalar type does not match manifest"))

    loaded = Dict{String,Any}(
        "manifest" => manifest,
        "payload" => payload,
        "payload_verified" => true,
        "verified_payload_sha256" => actual_hash,
        "verified_payload_bytes" => length(bytes)
    )
    FuzzySphereCore.verify_checkpoint_integrity(loaded, request) ||
        throw(ArgumentError("checkpoint payload fails strict status, length, finite, tolerance, or orthogonality validation"))
    return loaded
end

function quarantine_checkpoint!(path::String)
    isfile(path) || return nothing
    timestamp = Dates.format(Dates.now(), dateformat"yyyymmddTHHMMSS.sss")
    archive = path * ".rejected." * timestamp
    isfile(archive) && (archive *= "." * string(time_ns() % 1_000_000_000))
    mv(path, archive; force=false)
    println("[CHECKPOINT] Rejected manifest preserved at: $archive")
    flush(stdout)
    return archive
end

"""Publish a finalized summary generation without truncating the previous record."""
function _publish_summary_generation!(generation::String, target::String)
    isfile(generation) || throw(ArgumentError("summary generation is missing: $generation"))
    ispath(target) && !isfile(target) &&
        throw(ArgumentError("summary target exists and is not a regular file: $target"))

    archive = nothing
    if isfile(target)
        archive = target * ".previous.$(getpid()).$(time_ns())"
        mv(target, archive; force=false)
    end
    try
        mv(generation, target; force=false)
    catch
        if archive !== nothing && isfile(archive) && !ispath(target)
            try
                mv(archive, target; force=false)
            catch restore_err
                @error "Could not restore previous summary.toml" archive target exception=(restore_err, catch_backtrace())
            end
        end
        rethrow()
    end
    archive === nothing || println("[SUMMARY] Previous summary preserved at: $archive")
    flush(stdout)
    return target
end

function _record_exception!(io, err)
    message = sprint(showerror, err)
    if io !== nothing && isopen(io)
        try
            summary_line(io, "failure_reason", toml_string(message))
            summary_line(io, "status", toml_string("FAILED"))
        catch write_err
            @error "Could not write failure summary" exception=(write_err, catch_backtrace())
        end
    else
        @error "Runner failed before opening summary.toml" exception=(err, catch_backtrace())
    end
    return :FAILED
end

function _write_eigenvalues!(io, values)
    values isa AbstractVector || return
    for (i, energy) in enumerate(values)
        energy isa Real && isfinite(energy) || continue
        summary_line(io, "E$(i-1)", @sprintf("%.15e", energy))
    end
end

function _sector_diagnostic_summary(values::AbstractVector)
    isempty(values) && return nothing
    energy_clusters = 1
    for i in 1:(length(values) - 1)
        if abs(values[i+1] - values[i]) > 1e-4 * max(1.0, abs(values[i]))
            energy_clusters += 1
        end
    end
    (; sector_lowest_energy_diagnostic=values[1],
       sector_first_gap_diagnostic=length(values) >= 2 ? values[2] - values[1] : nothing,
       sector_distinct_energy_cluster_count_diagnostic=energy_clusters)
end

function run_dqcp_sector(
    N::Int, two_L::Int, q1::Int, q2::Int, u1::Float64, v1::Float64,
    outdir::String, nev::Int=6, target_casimir::Float64=0.0;
    method::Symbol=:streaming_nullspace, tol::Float64=1e-10
)
    sumio = nothing
    summary_generation = nothing
    summary_generation_ready = false
    sector = nothing
    values = Float64[]
    result_payload = nothing
    ed_seconds = 0.0
    sector_dim = 0
    rss_post = 0.0
    started_at = time()
    try
        mkpath(outdir)
        summary_generation = joinpath(outdir,
            "summary.toml.generation.$(getpid()).$(time_ns()).tmp")
        sumio = open(summary_generation, "w")
        summary_generation_ready = true
        summary_line(sumio, "model", toml_string("SO5DQCP"))
        summary_line(sumio, "date", toml_string(string(Dates.now())))
        summary_line(sumio, "threads", Threads.nthreads())
        summary_line(sumio, "N", N)
        summary_line(sumio, "two_L", two_L)
        summary_line(sumio, "q1", q1)
        summary_line(sumio, "q2", q2)
        summary_line(sumio, "u1", u1)
        summary_line(sumio, "v1", v1)
        summary_line(sumio, "target_casimir", target_casimir)
        summary_line(sumio, "nev", nev)
        summary_line(sumio, "tol", tol)
        summary_line(sumio, "requested_method", toml_string(String(method)))
        summary_line(sumio, "solver_method_requested", toml_string(String(method)))

        if !(method in RUNNER_SUPPORTED_METHODS)
            summary_line(sumio, "solver_status", toml_string("not_started"))
            summary_line(sumio, "physical_validity", toml_string("NOT_EVALUATED"))
            summary_line(sumio, "failure_reason", toml_string("unsupported method: $(method)"))
            summary_line(sumio, "status", toml_string("FAILED"))
            return :FAILED
        end
        (nev >= 1 && isfinite(tol) && tol > 0 && isfinite(target_casimir) && isfinite(u1) && isfinite(v1)) ||
            throw(ArgumentError("nev must be positive and all requested numeric parameters must be finite; tol must be positive"))

        request = _request_identity(N, two_L, q1, q2, u1, v1, target_casimir, nev, tol, method)
        summary_line(sumio, "solver_method", toml_string(request["method"]))
        summary_line(sumio, "solver_method_requested", toml_string(request["method"]))
        summary_line(sumio, "source_fingerprint", toml_string(request["source_fingerprint"]))
        checkpoint_file = joinpath(outdir, "checkpoint_raw_eigs.toml")
        resumed = false
        loaded = nothing
        if isfile(checkpoint_file)
            println("[CHECKPOINT] Found existing checkpoint manifest: $checkpoint_file")
            try
                loaded = load_checkpoint_raw(checkpoint_file, request)
                resumed = true
            catch err
                message = sprint(showerror, err)
                @warn "[CHECKPOINT] Rejecting existing checkpoint and recomputing" reason=message
                summary_line(sumio, "checkpoint_rejected_reason", toml_string(message))
                archive = quarantine_checkpoint!(checkpoint_file)
                archive === nothing || summary_line(sumio, "checkpoint_rejected_archive", toml_string(basename(archive)))
            end
        end

        if resumed
            manifest = loaded["manifest"]
            result_payload = loaded["payload"]
            values = result_payload["values"]
            ed_seconds = Float64(result_payload["ed_seconds"])
            sector_dim = Int(result_payload["sector_dim"])
            summary_line(sumio, "resumed_from_checkpoint", "true")
            # A checkpoint is accepted only against the current source fingerprint
            # and method-bearing request identity, so its route is the validated
            # request even though the payload does not store the inner kernel.
            summary_line(sumio, "solver_method_actual", toml_string(request["method"]))
            summary_line(sumio, "solver_kernel_method", toml_string("not_observed_from_checkpoint"))
            summary_line(sumio, "solver_status", toml_string(manifest["solver_status"]))
            summary_line(sumio, "representation_status", toml_string(manifest["representation_status"]))
            summary_line(sumio, "window_status", toml_string(manifest["window_status"]))
            summary_line(sumio, "window_evidence_grade", toml_string(manifest["window_evidence_grade"]))
            summary_line(sumio, "window_complete", "true")
            summary_line(sumio, "convergence_passed", "true")
            summary_line(sumio, "representation_passed", "true")
            summary_line(sumio, "window_passed", "true")
            summary_line(sumio, "ed_max_residual", @sprintf("%.3e", maximum(result_payload["residuals"])))
            summary_line(sumio, "full_casimir_max_residual", @sprintf("%.3e", maximum(result_payload["casimir_residuals"])))
            summary_line(sumio, "casimir_expectation_max_dev_diagnostic", @sprintf("%.3e", maximum(result_payload["c2_dev"])))
            summary_line(sumio, "sector_dim", sector_dim)
        else
            summary_line(sumio, "resumed_from_checkpoint", "false")
            resource_model = try
                _dqcp_build_resource_model(N, two_L, q1, q2)
            catch err
                _reject_unmodelled_dqcp_stage!(sumio, "sector_build", err)
            end
            _admit_dqcp_stage!(sumio, "sector_build", resource_model.components)
            summary_line(sumio, "resource_sector_build_dimension", resource_model.dimension)
            t0 = time()
            println("Building block lazy sector N=$N...")
            build_tower = resource_model.tower
            sector = SO5DQCP.build_block_lazy_sector(N; two_L=two_L, q1=q1, q2=q2,
                tower=build_tower)
            resource_model = nothing
            build_tower = nothing
            sector_dim = sector.dim
            sync_purge_memory!("Post-Assembly Memory Purge (N=$N, 2L=$two_L)"; wait_seconds=2.0, verbose=true)
            summary_line(sumio, "sector_dim", sector_dim)
            summary_line(sumio, "assembly_seconds", round(time() - t0, digits=1))
            record_memory_summary!(sumio, "post_assembly")
            tol_null = request["tol_null"]
            println("Solving sector using method=$(method), tol=$tol, tol_null=$tol_null, tol_casimir=$tol...")
            solve_components = try
                _dqcp_solver_resource_components(sector, nev)
            catch err
                _reject_unmodelled_dqcp_stage!(sumio, "pre_solve", err)
            end
            _admit_dqcp_stage!(sumio, "pre_solve", solve_components)
            t1 = time()
            sol = SO5DQCP.solve_dqcp_sector(sector, u1, v1;
                method=method, target_casimir=target_casimir, nev=nev,
                tol=tol, tol_casimir=tol)
            actual_method = get(sol.info, :actual_method, :missing)
            String(actual_method) == request["method"] ||
                throw(ArgumentError("solver reported actual method $actual_method for requested method $(request["method"])"))
            kernel_method = get(sol.info, :kernel_method, get(sol.info, :method, :missing))
            summary_line(sumio, "solver_method_actual", toml_string(String(actual_method)))
            summary_line(sumio, "solver_kernel_method", toml_string(String(kernel_method)))
            ed_seconds = round(time() - t1, digits=1)
            validation = validate_solver_result(sol; sector_dim=sector_dim, nev=nev, tol=tol, tol_casimir=tol)
            summary_line(sumio, "solver_status", toml_string(validation.solver_status))
            summary_line(sumio, "representation_status", toml_string(validation.representation_status))
            summary_line(sumio, "window_status", toml_string(validation.window_status))
            summary_line(sumio, "window_evidence_grade", toml_string(validation.window_evidence_grade))
            summary_line(sumio, "window_complete", validation.window_complete ? "true" : "false")
            summary_line(sumio, "convergence_passed", validation.numerical_passed ? "true" : "false")
            summary_line(sumio, "representation_passed", validation.representation_passed ? "true" : "false")
            summary_line(sumio, "window_passed", validation.window_passed ? "true" : "false")
            summary_line(sumio, "ed_max_residual", isfinite(validation.max_residual) ? @sprintf("%.3e", validation.max_residual) : toml_string("unavailable"))
            summary_line(sumio, "full_casimir_max_residual", isfinite(validation.max_casimir_residual) ? @sprintf("%.3e", validation.max_casimir_residual) : toml_string("unavailable"))
            summary_line(sumio, "casimir_expectation_max_dev_diagnostic", isfinite(validation.max_c2_dev) ? @sprintf("%.3e", validation.max_c2_dev) : toml_string("unavailable"))
            summary_line(sumio, "solver_diagnostics", toml_string(join(validation.reasons, "; ")))
            values = validation.values
            result_payload = validation
            sector = nothing
            sync_purge_memory!("Post-Solve Cleanup"; wait_seconds=1.0, verbose=true)
            record_memory_summary!(sumio, "post_solve")
            summary_line(sumio, "ed_seconds", ed_seconds)
            if validation.passed
                save_checkpoint_raw(checkpoint_file;
                    values=validation.values, vectors=validation.vectors,
                    residuals=validation.residuals, c2_dev=validation.c2_dev,
                    casimir_residuals=validation.casimir_residuals,
                    ed_seconds=ed_seconds, sector_dim=sector_dim, request=request,
                    solver_status=:converged, representation_status=:verified,
                    window_status=:complete,
                    window_evidence_grade=:exhaustive_full_space,
                    window_complete=true)
                summary_line(sumio, "checkpoint_status", toml_string("COMMITTED"))
            else
                summary_line(sumio, "checkpoint_status", toml_string("NOT_SAVED_UNVERIFIED_RESULT"))
            end
        end

        _write_eigenvalues!(sumio, values)
        is_valid = resumed || (result_payload !== nothing && result_payload.passed === true)
        numerical_passed = resumed || (result_payload !== nothing && result_payload.numerical_passed)
        summary_line(sumio, "task_scope", toml_string("SECTOR_ONLY"))
        summary_line(sumio, "numerical_status", toml_string(numerical_passed ? "CONVERGED" : "FAILED_OR_UNVERIFIED"))
        summary_line(sumio, "physics_status", toml_string(is_valid ? "SECTOR_ONLY_DIAGNOSTIC" : "REJECTED"))
        summary_line(sumio, "physical_validity", toml_string(is_valid ? "VALID_SECTOR_RESULT" : "INVALID_OR_INCOMPLETE_RESULT"))
        sector_diagnostics = is_valid ? _sector_diagnostic_summary(values) : nothing
        if sector_diagnostics !== nothing
            summary_line(sumio, "sector_lowest_energy_diagnostic",
                @sprintf("%.15e", sector_diagnostics.sector_lowest_energy_diagnostic))
            sector_diagnostics.sector_first_gap_diagnostic === nothing ||
                summary_line(sumio, "sector_first_gap_diagnostic",
                    @sprintf("%.15e", sector_diagnostics.sector_first_gap_diagnostic))
            summary_line(sumio, "sector_distinct_energy_cluster_count_diagnostic",
                sector_diagnostics.sector_distinct_energy_cluster_count_diagnostic)
        else
            summary_line(sumio, "sector_diagnostic_warning", toml_string("REJECTED_UNCONVERGED_OR_UNVERIFIED"))
        end
        summary_line(sumio, "total_seconds", round(time() - started_at, digits=1))
        summary_line(sumio, "status", toml_string(is_valid ? "SUCCESS" : "FAILED"))
        flush(sumio)
        if is_valid
            println("[CHECKPOINT PRESERVED] Verified checkpoint retained at $(checkpoint_file) for audit.")
            println("DONE DQCP N=$N two_L=$two_L")
            flush(stdout)
            return :SUCCESS
        end
        println("DQCP N=$N two_L=$two_L did not satisfy all requested quality gates.")
        flush(stdout)
        return :FAILED
    catch err
        return _record_exception!(sumio, err)
    finally
        sector = nothing
        if sumio !== nothing && isopen(sumio)
            try
                close(sumio)
                sumio = nothing
            catch close_err
                @error "Could not close summary.toml" exception=(close_err, catch_backtrace())
            end
        end
        if summary_generation_ready && sumio === nothing && isfile(summary_generation)
            try
                _publish_summary_generation!(summary_generation, joinpath(outdir, "summary.toml"))
            catch publish_err
                @error "Could not publish summary generation; previous summary.toml is preserved" generation=summary_generation exception=(publish_err, catch_backtrace())
            end
        end
    end
end

function run_dqcp_sector(
    N::Int, two_L::Int, q1::Int, q2::Int, u1::Float64, v1::Float64,
    outdir::String, nev::Int, target_casimir::Float64, tol::Float64;
    method::Symbol=:streaming_nullspace
)
    return run_dqcp_sector(N, two_L, q1, q2, u1, v1, outdir, nev, target_casimir; method=method, tol=tol)
end

if abspath(PROGRAM_FILE) == @__FILE__
    N = parse(Int, ARGS[1])
    two_L = parse(Int, ARGS[2])
    q1 = parse(Int, ARGS[3])
    q2 = parse(Int, ARGS[4])
    u1 = parse(Float64, ARGS[5])
    v1 = parse(Float64, ARGS[6])
    outdir = ARGS[7]
    nev = length(ARGS) >= 8 ? parse(Int, ARGS[8]) : 6
    casimir = length(ARGS) >= 9 ? parse(Float64, ARGS[9]) : 0.0
    method = length(ARGS) >= 10 ? Symbol(lstrip(ARGS[10], ':')) : :streaming_nullspace
    tol = length(ARGS) >= 11 ? parse(Float64, ARGS[11]) : 1e-10
    res = run_dqcp_sector(N, two_L, q1, q2, u1, v1, outdir, nev, casimir; method=method, tol=tol)
    res == :SUCCESS || exit(1)
end
