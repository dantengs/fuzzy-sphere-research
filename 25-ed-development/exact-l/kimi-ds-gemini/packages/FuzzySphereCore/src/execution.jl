"""Small hard ceiling for generic task fan-out; callers may choose a lower cap."""
const DEFAULT_EXECUTION_WORKER_CAP = 2
const MAX_EXECUTION_WORKER_CAP = 4
const DEFAULT_PREFETCH_ENABLED = false
const ADMISSIBLE_MEMORY_CLAIM_SOURCES =
    ("measured_upper_bound", "proven_upper_bound", "conservative_array_estimate")

"""
    ExecutionResourcePlan(; ...)

Complete, caller-supplied budget for bounded_map concurrency. Memory claims are
bytes: baseline covers process/job descriptors, the caller-owned complete input
vector, result-vector slots, and other resident shared data;
each task has transient working bytes and retained result bytes. Claims must be
measured upper bounds, proven upper bounds, or explicitly scoped conservative
array estimates. The latter is not an RSS prediction and must not be described
as one; callers must include every concurrently live array and a safety margin.
The per-task claim vectors are aligned with the input vector order, which must
remain unchanged for the duration of the call.
"""
struct ExecutionResourcePlan
    complete::Bool
    worker_cap::Int
    cpu_budget::Int
    julia_threads::Int
    blas_threads::Int
    memory_budget_bytes::Union{Nothing,Int}
    baseline_memory_bytes::Union{Nothing,Int}
    safety_margin_bytes::Union{Nothing,Int}
    task_working_bytes::Vector{Union{Nothing,Int}}
    task_retained_bytes::Vector{Union{Nothing,Int}}
    task_memory_sources::Vector{String}
    prefetch_enabled::Bool
end

function ExecutionResourcePlan(; complete::Bool=false,
        worker_cap::Integer=DEFAULT_EXECUTION_WORKER_CAP,
        cpu_budget::Integer=max(1, Threads.nthreads()),
        julia_threads::Integer=Threads.nthreads(),
        blas_threads::Integer=BLAS.get_num_threads(),
        memory_budget_bytes=nothing, baseline_memory_bytes=nothing,
        safety_margin_bytes=nothing, task_working_bytes=Union{Nothing,Int}[],
        task_retained_bytes=Union{Nothing,Int}[],
        task_memory_sources=String[],
        prefetch_enabled::Bool=DEFAULT_PREFETCH_ENABLED)
    as_bytes(value) = isnothing(value) ? nothing : Int(value)
    work = Union{Nothing,Int}[as_bytes(value) for value in task_working_bytes]
    retained = Union{Nothing,Int}[as_bytes(value) for value in task_retained_bytes]
    sources = String[string(value) for value in task_memory_sources]
    ExecutionResourcePlan(complete, Int(worker_cap), Int(cpu_budget), Int(julia_threads),
        Int(blas_threads), as_bytes(memory_budget_bytes), as_bytes(baseline_memory_bytes),
        as_bytes(safety_margin_bytes), work, retained, sources, prefetch_enabled)
end

function _execution_plan_errors(plan::ExecutionResourcePlan, njobs::Int)
    errors = String[]
    plan.complete || push!(errors, "shared execution plan is incomplete")
    1 <= plan.worker_cap <= MAX_EXECUTION_WORKER_CAP ||
        push!(errors, "worker cap must be in 1:$MAX_EXECUTION_WORKER_CAP")
    plan.cpu_budget > 0 || push!(errors, "CPU budget must be positive")
    plan.julia_threads > 0 || push!(errors, "Julia thread budget must be positive")
    plan.blas_threads > 0 || push!(errors, "BLAS thread budget must be positive")
    plan.julia_threads <= Threads.nthreads() ||
        push!(errors, "declared Julia thread budget exceeds Threads.nthreads()")
    plan.blas_threads == BLAS.get_num_threads() ||
        push!(errors, "declared BLAS thread budget differs from the active BLAS setting")
    thread_pressure = try
        Base.Checked.checked_mul(plan.julia_threads, plan.blas_threads)
    catch err
        err isa OverflowError || rethrow()
        nothing
    end
    isnothing(thread_pressure) && push!(errors, "Julia/BLAS thread product overflows the CPU budget")
    !isnothing(thread_pressure) && thread_pressure > plan.cpu_budget &&
        push!(errors, "Julia/BLAS thread product exceeds the CPU budget")
    length(plan.task_working_bytes) == njobs ||
        push!(errors, "working-memory claims do not cover the complete job plan")
    length(plan.task_retained_bytes) == njobs ||
        push!(errors, "retained-memory claims do not cover the complete job plan")
    length(plan.task_memory_sources) == njobs ||
        push!(errors, "memory claim sources do not cover the complete job plan")
    if length(plan.task_working_bytes) == njobs &&
       length(plan.task_retained_bytes) == njobs &&
       length(plan.task_memory_sources) == njobs
        for i in 1:njobs
            work = plan.task_working_bytes[i]
            retained = plan.task_retained_bytes[i]
            !isnothing(work) && work >= 0 ||
                push!(errors, "job $i has no nonnegative working-memory upper bound")
            !isnothing(retained) && retained >= 0 ||
                push!(errors, "job $i has no nonnegative retained-memory upper bound")
            plan.task_memory_sources[i] in ADMISSIBLE_MEMORY_CLAIM_SOURCES ||
                push!(errors, "job $i memory source must be measured_upper_bound, proven_upper_bound, or conservative_array_estimate")
        end
    end
    !isnothing(plan.memory_budget_bytes) && plan.memory_budget_bytes > 0 ||
        push!(errors, "a positive memory budget in bytes is required")
    !isnothing(plan.baseline_memory_bytes) && plan.baseline_memory_bytes >= 0 ||
        push!(errors, "a nonnegative shared baseline in bytes is required")
    !isnothing(plan.safety_margin_bytes) && plan.safety_margin_bytes >= 0 ||
        push!(errors, "a nonnegative safety margin in bytes is required")
    errors
end

function _admission_indices(values)
    raw = collect(values)
    all(value -> value isa Integer && !(value isa Bool), raw) || return nothing
    try
        Int[value for value in raw]
    catch err
        (err isa InexactError || err isa OverflowError) || rethrow()
        nothing
    end
end

"""
    admit_execution_task(plan, active, next; completed=Int[], purpose=:worker)

Verifiable admission hook for one next task. It requires a complete plan,
current worker/thread settings, high-water memory claims for active and next
tasks, retained-output claims for completed consumers, and a reserved margin.
    No resource estimate is inferred here; explicitly marked conservative
    array estimates are accepted with their scope and caller-provided margin.
"""
function admit_execution_task(plan::ExecutionResourcePlan, active, next::Integer;
                              completed=Int[], purpose::Symbol=:worker)
    njobs = length(plan.task_working_bytes)
    errors = _execution_plan_errors(plan, njobs)
    if !isempty(errors)
        return (; admitted=false, reason=join(errors, "; "), projected_memory_bytes=nothing)
    end
    next isa Bool &&
        return (; admitted=false, reason="next task index must be an integer index, not Bool", projected_memory_bytes=nothing)
    purpose in (:worker, :prefetch) ||
        return (; admitted=false, reason="unknown admission purpose $purpose", projected_memory_bytes=nothing)
    purpose == :prefetch && !plan.prefetch_enabled &&
        return (; admitted=false, reason="prefetch is disabled by default", projected_memory_bytes=nothing)

    active_ids, completed_ids = _admission_indices(active), _admission_indices(completed)
    isnothing(active_ids) &&
        return (; admitted=false, reason="active task indices must fit Int and be integers", projected_memory_bytes=nothing)
    isnothing(completed_ids) &&
        return (; admitted=false, reason="completed task indices must fit Int and be integers", projected_memory_bytes=nothing)
    all(i -> 1 <= i <= njobs, active_ids) ||
        return (; admitted=false, reason="active task index is outside the complete plan", projected_memory_bytes=nothing)
    all(i -> 1 <= i <= njobs, completed_ids) ||
        return (; admitted=false, reason="completed task index is outside the complete plan", projected_memory_bytes=nothing)
    1 <= next <= njobs ||
        return (; admitted=false, reason="next task index is outside the complete plan", projected_memory_bytes=nothing)
    length(unique(active_ids)) == length(active_ids) ||
        return (; admitted=false, reason="active task indices are duplicated", projected_memory_bytes=nothing)
    length(unique(completed_ids)) == length(completed_ids) ||
        return (; admitted=false, reason="completed task indices are duplicated", projected_memory_bytes=nothing)
    isempty(intersect(Set(active_ids), Set(completed_ids))) ||
        return (; admitted=false, reason="a task cannot be both active and completed", projected_memory_bytes=nothing)
    (next in active_ids || next in completed_ids) &&
        return (; admitted=false, reason="next task is already active or completed", projected_memory_bytes=nothing)

    max_workers = min(plan.worker_cap, fld(plan.cpu_budget, plan.blas_threads),
                      plan.julia_threads, Threads.nthreads())
    length(active_ids) + 1 <= max_workers ||
        return (; admitted=false, reason="worker/thread budget is exhausted", projected_memory_bytes=nothing)

    working = plan.task_working_bytes
    retained = plan.task_retained_bytes
    projected = try
        total = Base.Checked.checked_add(plan.baseline_memory_bytes::Int,
                                         plan.safety_margin_bytes::Int)
        for i in completed_ids
            total = Base.Checked.checked_add(total, retained[i]::Int)
        end
        for i in active_ids
            total = Base.Checked.checked_add(total,
                Base.Checked.checked_add(working[i]::Int, retained[i]::Int))
        end
        total = Base.Checked.checked_add(total,
            Base.Checked.checked_add(working[next]::Int, retained[next]::Int))
        total
    catch err
        err isa OverflowError || rethrow()
        return (; admitted=false, reason="projected memory claim overflows Int bytes",
                projected_memory_bytes=nothing)
    end
    budget = plan.memory_budget_bytes::Int
    projected <= budget ||
        return (; admitted=false, reason="baseline + active + next + retained + margin exceeds memory budget",
                projected_memory_bytes=projected)
    (; admitted=true, reason="admitted by complete shared plan", projected_memory_bytes=projected)
end

const SLURM_MEMORY_MIB = Int64(1024)^2
const MIN_SLURM_MEMORY_MARGIN_BYTES = 1024^3

function _slurm_mem_per_node_bytes(env)
    raw = get(env, "SLURM_MEM_PER_NODE", nothing)
    raw isa AbstractString || return nothing, "SLURM_MEM_PER_NODE is missing"
    text = strip(raw)
    isempty(text) && return nothing, "SLURM_MEM_PER_NODE is empty"
    all(c -> '0' <= c <= '9', text) ||
        return nothing, "SLURM_MEM_PER_NODE must be an integer number of MiB"
    mib = tryparse(Int64, text)
    (mib === nothing || mib <= 0) &&
        return nothing, "SLURM_MEM_PER_NODE must be a positive integer number of MiB"
    bytes = try
        Base.Checked.checked_mul(mib, SLURM_MEMORY_MIB)
    catch err
        err isa OverflowError || rethrow()
        return nothing, "SLURM_MEM_PER_NODE overflows bytes"
    end
    bytes <= typemax(Int) || return nothing, "SLURM_MEM_PER_NODE exceeds this process's addressable byte count"
    Int(bytes), "SLURM_MEM_PER_NODE MiB converted to bytes"
end

function _slurm_memory_bytes(value, name::AbstractString)
    value isa Integer && !(value isa Bool) || return nothing, "$name must be an integer byte count"
    value > 0 || return nothing, "$name must be positive"
    bytes = try
        Int128(value)
    catch
        return nothing, "$name is outside the supported byte range"
    end
    bytes <= typemax(Int) || return nothing, "$name exceeds this process's addressable byte count"
    Int(bytes), ""
end

function _slurm_memory_array_sum(array_components)
    array_components isa AbstractVector ||
        return nothing, (), "array_components must be a vector of name => byte-count pairs"
    names = String[]
    values = Int[]
    total = 0
    for component in array_components
        component isa Pair ||
            return nothing, (), "each array component must be a name => byte-count pair"
        name, bytes = string(first(component)), last(component)
        isempty(name) && return nothing, (), "array component names must not be empty"
        bytes isa Integer && !(bytes isa Bool) && bytes >= 0 ||
            return nothing, (), "array component $name must have a nonnegative integer byte count"
        normalized = try
            Int(bytes)
        catch err
            (err isa InexactError || err isa OverflowError) || rethrow()
            return nothing, (), "array component $name exceeds this process's addressable byte count"
        end
        total = try
            Base.Checked.checked_add(total, normalized)
        catch err
            err isa OverflowError || rethrow()
            return nothing, (), "simultaneous array estimate overflows Int bytes"
        end
        push!(names, name)
        push!(values, normalized)
    end
    isempty(names) && return nothing, (), "at least one simultaneous array component is required"
    components = Tuple(names[i] => values[i] for i in eachindex(names))
    total, components, ""
end

function _slurm_current_rss_bytes()
    isdefined(@__MODULE__, :MemoryGovernance) ||
        return nothing, "MemoryGovernance is not loaded"
    measurement = getfield(@__MODULE__, :MemoryGovernance).memory_measurement(:current_rss)
    measurement.available || return nothing, "current RSS measurement is unavailable: $(measurement.source)"
    bytes = measurement.value
    bytes isa Integer && bytes >= 0 && bytes <= typemax(Int) ||
        return nothing, "current RSS measurement is outside the supported byte range"
    Int(bytes), measurement.source
end

"""Fail-closed admission for one Cluster/Slurm workload.

`array_components` must enumerate the arrays that can be live together at the
requested stage. This is an explicit conservative array model, not an RSS
prediction. The measured current process RSS is the baseline, and a safety
margin reserves memory for unmodeled runtime/allocator overhead. In a Slurm
process the request and scheduler-reported per-node limit both default to
`SLURM_MEM_PER_NODE`; that environment field does not expose an independent
request-versus-grant measurement. Callers may provide a stricter request or a
separately observed grant with `request_bytes`/`grant_bytes`.

Admission is rejected when the job allocation, current RSS, a complete array
model, or any byte count is unavailable or invalid.
"""
function admit_slurm_memory(stage::AbstractString, array_components;
        env=ENV, model_complete::Bool=false, baseline_rss_bytes=nothing,
        request_bytes=nothing, grant_bytes=nothing, safety_margin_bytes=nothing)
    requested = nothing
    granted = nothing
    allocation_limit = nothing
    baseline = nothing
    array_bytes = nothing
    margin = nothing
    estimate = nothing
    budget = nothing
    request_source = "unavailable"
    grant_source = "unavailable"
    baseline_source = "unavailable"
    components = ()
    reason = ""
    function result(admitted::Bool, explanation::String)
        (; stage=String(stage), admitted, model_complete,
           status=admitted ? :admitted : :rejected,
           reason=explanation, requested_bytes=requested, granted_bytes=granted,
           allocation_limit_bytes=allocation_limit, baseline_rss_bytes=baseline,
           baseline_source, array_bytes, array_components=components,
           safety_margin_bytes=margin, estimate_bytes=estimate, budget_bytes=budget,
           request_source, grant_source,
           claim_scope=model_complete ?
               "measured current RSS + explicit simultaneous-array estimate + reserved margin; not exact RSS" :
               "incomplete-model diagnostic only; component bytes are not a peak estimate")
    end

    job_id = get(env, "SLURM_JOB_ID", nothing)
    job_id isa AbstractString && !isempty(strip(job_id)) ||
        return result(false, "SLURM_JOB_ID is missing; this admission requires an active Slurm allocation")
    scheduler_limit, scheduler_source = _slurm_mem_per_node_bytes(env)
    isnothing(scheduler_limit) && return result(false, scheduler_source)
    allocation_limit = scheduler_limit

    requested = if isnothing(request_bytes)
        request_source = scheduler_source
        scheduler_limit
    else
        value, parse_reason = _slurm_memory_bytes(request_bytes, "request_bytes")
        isnothing(value) && return result(false, parse_reason)
        request_source = "caller-supplied request_bytes"
        value
    end
    granted = if isnothing(grant_bytes)
        grant_source = "SLURM_MEM_PER_NODE (no separate grant field is available in-process)"
        scheduler_limit
    else
        value, parse_reason = _slurm_memory_bytes(grant_bytes, "grant_bytes")
        isnothing(value) && return result(false, parse_reason)
        grant_source = "caller-supplied grant_bytes"
        value
    end
    budget = min(allocation_limit, requested, granted)

    if isnothing(baseline_rss_bytes)
        baseline, baseline_source = _slurm_current_rss_bytes()
        isnothing(baseline) && return result(false, baseline_source)
    else
        baseline, parse_reason = _slurm_memory_bytes(baseline_rss_bytes, "baseline_rss_bytes")
        isnothing(baseline) && return result(false, parse_reason)
        baseline_source = "caller-supplied baseline_rss_bytes"
    end

    array_bytes, components, component_reason = _slurm_memory_array_sum(array_components)
    isnothing(array_bytes) && return result(false, component_reason)
    if isnothing(safety_margin_bytes)
        proportional_margin = try
            div(budget, 4)
        catch err
            err isa OverflowError || rethrow()
            return result(false, "default Slurm safety-margin calculation overflows")
        end
        margin = max(MIN_SLURM_MEMORY_MARGIN_BYTES, proportional_margin)
    else
        safety_margin_bytes isa Integer && !(safety_margin_bytes isa Bool) &&
            safety_margin_bytes >= 0 ||
            return result(false, "safety_margin_bytes must be a nonnegative integer")
        margin = try
            Int(safety_margin_bytes)
        catch err
            (err isa InexactError || err isa OverflowError) || rethrow()
            return result(false, "safety_margin_bytes exceeds this process's addressable byte count")
        end
    end

    estimate = try
        Base.Checked.checked_add(Base.Checked.checked_add(baseline, array_bytes), margin)
    catch err
        err isa OverflowError || rethrow()
        return result(false, "estimated peak byte count overflows Int")
    end
    model_complete || return result(false, "simultaneous-array model is marked incomplete")
    blas_threads = BLAS.get_num_threads()
    julia_threads = max(1, Threads.nthreads())
    plan = ExecutionResourcePlan(complete=true, worker_cap=1,
        cpu_budget=julia_threads * blas_threads,
        julia_threads=julia_threads, blas_threads=blas_threads,
        memory_budget_bytes=budget, baseline_memory_bytes=baseline,
        safety_margin_bytes=margin, task_working_bytes=[array_bytes],
        task_retained_bytes=[0], task_memory_sources=["conservative_array_estimate"])
    decision = admit_execution_task(plan, Int[], 1)
    estimate = decision.projected_memory_bytes
    decision.admitted || return result(false, decision.reason)
    result(true, "admitted by ExecutionResourcePlan using explicit simultaneous-array estimate")
end

function _execution_waves(plan::ExecutionResourcePlan, njobs::Int, requested_workers::Int)
    errors = _execution_plan_errors(plan, njobs)
    isempty(errors) || throw(ArgumentError(join(errors, "; ")))
    requested_workers > 0 || throw(ArgumentError("workers must be positive"))
    workers = min(requested_workers, plan.worker_cap, MAX_EXECUTION_WORKER_CAP,
                  fld(plan.cpu_budget, plan.blas_threads), plan.julia_threads,
                  Threads.nthreads())
    workers >= 1 || throw(ArgumentError("no worker fits the current thread/CPU budget"))
    waves = Vector{Vector{Int}}()
    completed = Int[]
    active = Int[]
    for next in 1:njobs
        if length(active) >= workers
            push!(waves, copy(active))
            append!(completed, active)
            empty!(active)
        end
        decision = admit_execution_task(plan, active, next; completed)
        if decision.admitted
            push!(active, next)
            continue
        end
        if isempty(active)
            throw(ArgumentError("execution plan rejects job $next: $(decision.reason)"))
        end
        push!(waves, copy(active))
        append!(completed, active)
        empty!(active)
        retry = admit_execution_task(plan, active, next; completed)
        retry.admitted ||
            throw(ArgumentError("execution plan rejects job $next: $(retry.reason)"))
        push!(active, next)
    end
    isempty(active) || push!(waves, copy(active))
    waves
end

function _run_in_owned_workspace(f, item)
    if isdefined(@__MODULE__, :MemoryGovernance)
        governance = getfield(@__MODULE__, :MemoryGovernance)
        return governance.with_workspace_arena(() -> f(item))
    end
    f(item)
end

function _map_item(f, item)
    try
        _run_in_owned_workspace(f, item)
    catch err
        # Interrupts/cancellation must unwind the task-owned arena and reach
        # the caller; only ordinary job failures are eligible for :return.
        err isa InterruptException && rethrow()
        err
    end
end

"""
    bounded_map(f, jobs; workers=min(2, Threads.nthreads()), onerror=:throw,
                resource_plan=nothing)

Run jobs in input order. Without a complete resource plan the default call is
serial and does not prefetch task payloads. An explicit `workers > 1` without
a complete plan is rejected, so a caller's concurrency request is never
silently ignored. With a plan, only jobs admitted by `admit_execution_task`
are run concurrently. Planned execution requires a caller-owned `AbstractVector`
so the complete input is already materialized and can be included in the shared
baseline claim; iterators are not collected as a hidden prefetch. The input
vector must not be mutated while work is active. Each callback owns a temporary workspace scope;
cancellation/error cleanup releases that scope only and never clears shared
process caches.
"""
function bounded_map(f, jobs; workers=nothing,
                     onerror=:throw, resource_plan=nothing)
    requested_workers = if isnothing(workers)
        min(DEFAULT_EXECUTION_WORKER_CAP, max(1, Threads.nthreads()))
    else
        workers isa Integer || throw(ArgumentError("workers must be an integer"))
        Int(workers)
    end
    requested_workers >= 1 || throw(ArgumentError("workers must be positive"))
    onerror in (:throw, :return) || throw(ArgumentError("onerror must be :throw or :return"))
    results = Any[]
    if isnothing(resource_plan)
        !isnothing(workers) && requested_workers > 1 &&
            throw(ArgumentError("workers > 1 requires a complete ExecutionResourcePlan"))
        # The safe default streams descriptors one at a time and keeps no
        # speculative next task resident.
        for item in jobs
            value = _map_item(f, item)
            push!(results, value)
            onerror == :throw && value isa Exception && throw(value)
        end
        return results
    end
    resource_plan isa ExecutionResourcePlan ||
        throw(ArgumentError("resource_plan must be an ExecutionResourcePlan"))
    jobs isa AbstractVector ||
        throw(ArgumentError("resource-plan execution requires a caller-owned AbstractVector; iterator collection would prefetch task payloads"))
    firstindex(jobs) == 1 && lastindex(jobs) == length(jobs) ||
        throw(ArgumentError("resource-plan execution requires a 1-based task vector"))
    items = jobs
    isempty(items) && return Any[]
    waves = _execution_waves(resource_plan, length(items), requested_workers)
    results = Vector{Any}(undef, length(items))
    for wave in waves
        if length(wave) == 1
            i = only(wave)
            results[i] = _map_item(f, items[i])
            continue
        end
        @sync for i in wave
            Threads.@spawn results[i] = _map_item(f, items[i])
        end
    end
    if onerror == :throw
        failed = findfirst(x -> x isa Exception, results)
        isnothing(failed) || throw(results[failed])
    end
    results
end
