"""
    MemoryGovernance

Model-agnostic memory lifecycle and transient resource governance for large-scale
quantum many-body and conformal field theory calculations.
"""
module MemoryGovernance

using Base.Threads

export ComputePhase, PHASE_SETUP, PHASE_ALGEBRA, PHASE_TASK_LOWERING, PHASE_SOLVE, PHASE_TEARDOWN,
       AbstractSectorAdapter, strip_transients!, can_strip,
       ScopedShardCache, get_or_compute!, evict_all!,
       PhaseGovernor, enter_phase!, with_phase,
       WorkspaceArena, with_workspace_arena, with_workspace,
       workspace_cache_size, workspace_cache_capacity, clear_workspace_caches!,
       MemoryMeasurement, memory_measurement, memory_measurements,
       sync_purge_memory!, get_proc_rss_gib

@enum ComputePhase begin
    PHASE_SETUP = 1
    PHASE_ALGEBRA = 2
    PHASE_TASK_LOWERING = 3
    PHASE_SOLVE = 4
    PHASE_TEARDOWN = 5
end
abstract type AbstractSectorAdapter end
strip_transients!(adapter::AbstractSectorAdapter) = adapter
can_strip(::AbstractSectorAdapter) = false

# Execution scratch is borrowed from a task-owned arena. Explicit scopes and
# legacy callers both use a bounded plan cache so long-lived tasks and large
# scoped actions cannot retain an unbounded history of operator workspaces.
const DEFAULT_WORKSPACE_CACHE_CAPACITY = 8
const WORKSPACE_SCOPE_KEY = :__FS_workspace_arena_stack__
const WORKSPACE_FALLBACK_KEY = :__FS_workspace_arena_fallback__
const WORKSPACE_OWNER_KEY = :__FS_workspace_arena_owner__

mutable struct WorkspaceArena
    entries::IdDict{Any,Any}
    order::Vector{Any}
    borrowed::IdDict{Any,Bool}
    owner::Task
    capacity::Int
end

function WorkspaceArena(; capacity::Int=DEFAULT_WORKSPACE_CACHE_CAPACITY, owner::Task=current_task())
    capacity > 0 || throw(ArgumentError("workspace arena capacity must be positive"))
    WorkspaceArena(IdDict{Any,Any}(), Any[], IdDict{Any,Bool}(), owner, capacity)
end

function _task_workspace_stack!(tls)
    if get(tls, WORKSPACE_OWNER_KEY, nothing) !== current_task()
        stack = WorkspaceArena[]
        tls[WORKSPACE_SCOPE_KEY] = stack
        tls[WORKSPACE_OWNER_KEY] = current_task()
        return stack
    end
    get!(tls, WORKSPACE_SCOPE_KEY) do
        WorkspaceArena[]
    end
end

function _active_workspace_arena()
    tls = task_local_storage()
    stack = get(tls, WORKSPACE_SCOPE_KEY, nothing)
    owner = get(tls, WORKSPACE_OWNER_KEY, nothing)
    if owner === current_task() && stack !== nothing && !isempty(stack)
        arena = last(stack)
        # Some task launch paths may copy TLS values. Never borrow the
        # parent's mutable arena from a child task.
        arena.owner === current_task() && return arena
    end
    fallback = get(tls, WORKSPACE_FALLBACK_KEY, nothing)
    if fallback === nothing || fallback.owner !== current_task()
        fallback = WorkspaceArena(capacity=DEFAULT_WORKSPACE_CACHE_CAPACITY)
        tls[WORKSPACE_FALLBACK_KEY] = fallback
    end
    fallback
end

function _touch_workspace!(arena::WorkspaceArena, key)
    index = findfirst(k -> k === key, arena.order)
    index === nothing || deleteat!(arena.order, index)
    push!(arena.order, key)
    nothing
end

function _workspace_for!(arena::WorkspaceArena, key, create::Function)
    arena.owner === current_task() || throw(ArgumentError("workspace arena belongs to another task"))
    if haskey(arena.entries, key)
        _touch_workspace!(arena, key)
        return arena.entries[key], true
    end
    while length(arena.entries) >= arena.capacity
        # An active scratch object may be reached again by nested execution.
        # Never evict it: the caller will borrow from a nested overflow arena.
        index = findfirst(k -> !haskey(arena.borrowed, k), arena.order)
        index === nothing && return nothing, false
        evicted = arena.order[index]
        deleteat!(arena.order, index)
        delete!(arena.entries, evicted)
    end
    workspace = create()
    arena.entries[key] = workspace
    push!(arena.order, key)
    workspace, true
end

"""Run `f` with a task-owned execution arena that is cleared even on error.

Nested scopes receive independent arenas. The callback may accept the arena as
its sole argument; a zero-argument callback is also accepted.
"""
function with_workspace_arena(f::Function; capacity::Int=DEFAULT_WORKSPACE_CACHE_CAPACITY)
    arena = WorkspaceArena(capacity=capacity)
    tls = task_local_storage()
    stack = _task_workspace_stack!(tls)
    push!(stack, arena)
    try
        return applicable(f, arena) ? f(arena) : f()
    finally
        clear_workspace_arena!(arena)
        if !isempty(stack) && last(stack) === arena
            pop!(stack)
        else
            filter!(x -> x !== arena, stack)
        end
        if isempty(stack)
            delete!(tls, WORKSPACE_SCOPE_KEY)
            delete!(tls, WORKSPACE_OWNER_KEY)
        end
    end
end

function _with_borrowed_workspace(f::Function, arena::WorkspaceArena, key, create::Function)
    workspace, cached = _workspace_for!(arena, key, create)
    if !cached
        return with_workspace_arena(; capacity=arena.capacity) do nested
            _with_borrowed_workspace(f, nested, key, create)
        end
    end
    arena.borrowed[key] = true
    try
        return f(workspace)
    finally
        delete!(arena.borrowed, key)
    end
end

"""Use a plan's mutable workspace without sharing it across nested calls."""
function with_workspace(f::Function, key, create::Function)
    arena = _active_workspace_arena()
    if haskey(arena.borrowed, key)
        return with_workspace_arena() do nested
            _with_borrowed_workspace(f, nested, key, create)
        end
    end
    _with_borrowed_workspace(f, arena, key, create)
end

function clear_workspace_arena!(arena::WorkspaceArena)
    empty!(arena.entries)
    empty!(arena.order)
    nothing
end

"""Release workspace references owned by this task without touching other tasks."""
function clear_workspace_caches!()
    tls = task_local_storage()
    if haskey(tls, WORKSPACE_FALLBACK_KEY)
        fallback = tls[WORKSPACE_FALLBACK_KEY]
        fallback.owner === current_task() && clear_workspace_arena!(fallback)
    end
    if get(tls, WORKSPACE_OWNER_KEY, nothing) === current_task() && haskey(tls, WORKSPACE_SCOPE_KEY)
        for arena in tls[WORKSPACE_SCOPE_KEY]
            arena.owner === current_task() && clear_workspace_arena!(arena)
        end
    end
    nothing
end

workspace_cache_size() = length(_active_workspace_arena().entries)
workspace_cache_capacity() = _active_workspace_arena().capacity

struct ScopedShardCache{K, V}
    shards::Vector{Dict{K, V}}
    locks::Vector{ReentrantLock}
    name::Symbol
    function ScopedShardCache{K, V}(name::Symbol=:anonymous, nshards::Int=64) where {K, V}
        shards = [Dict{K, V}() for _ in 1:nshards]
        locks = [ReentrantLock() for _ in 1:nshards]
        new{K, V}(shards, locks, name)
    end
end

function get_or_compute!(cache::ScopedShardCache{K, V}, key::K, compute_fn::Function) where {K, V}
    idx = (mod(hash(key), length(cache.shards))) + 1
    lock(cache.locks[idx]) do
        get!(cache.shards[idx], key) do
            compute_fn()
        end
    end
end

function evict_all!(cache::ScopedShardCache)
    for i in eachindex(cache.shards)
        lock(cache.locks[i]) do
            empty!(cache.shards[i])
        end
    end
end

# Windows Native Process Memory Counters for C API
struct ProcessMemoryCounters
    cb::UInt32
    PageFaultCount::UInt32
    PeakWorkingSetSize::Csize_t
    WorkingSetSize::Csize_t
    QuotaPeakPagedPoolUsage::Csize_t
    QuotaPagedPoolUsage::Csize_t
    QuotaPeakNonPagedPoolUsage::Csize_t
    QuotaNonPagedPoolUsage::Csize_t
    PagefileUsage::Csize_t
    PeakPagefileUsage::Csize_t
end

const MemoryMeasurement = NamedTuple{
    (:value,:unit,:source,:kind,:available),
    Tuple{Union{Missing,Int64},String,String,Symbol,Bool}}

_memory_measurement(kind::Symbol,value::Union{Missing,Int64},source::String)::MemoryMeasurement =
    (value=value,unit="bytes",source=source,kind=kind,available=value!==missing)

function _normalize_native_bytes(value)
    (value === nothing || value === missing) && return missing
    bytes=try
        Int128(value)
    catch
        return missing
    end
    (bytes<0 || bytes>Int128(typemax(Int64))) && return missing
    Int64(bytes)
end

function _linux_status_kib(line::AbstractString)
    parts=split(line)
    length(parts)>=3 && parts[3]=="kB" || return missing
    kib=tryparse(Int64,parts[2])
    (kib===nothing || kib<0 || kib>div(typemax(Int64),1024)) && return missing
    kib*1024
end

function _linux_rss_measurements()
    current=missing
    peak=missing
    try
        for line in eachline("/proc/self/status")
            if startswith(line,"VmRSS:")
                current=_linux_status_kib(line)
            elseif startswith(line,"VmHWM:")
                peak=_linux_status_kib(line)
            end
            current!==missing && peak!==missing && break
        end
    catch
        # Unavailable values remain `missing`; Julia heap is measured separately.
    end
    (current=current,peak=peak,
     current_source="procfs:/proc/self/status:VmRSS (kB converted to bytes)",
     peak_source="procfs:/proc/self/status:VmHWM (kB converted to bytes)")
end

function _windows_rss_measurements()
    source="Win32 ProcessMemoryCounters unavailable"
    try
        pmc=Ref{ProcessMemoryCounters}(ProcessMemoryCounters(UInt32(sizeof(ProcessMemoryCounters)),0,0,0,0,0,0,0,0,0))
        process=ccall((:GetCurrentProcess,"Kernel32"),Ptr{Cvoid},())
        ret=try
            ccall((:K32GetProcessMemoryInfo,"Kernel32"),Cint,
                  (Ptr{Cvoid},Ref{ProcessMemoryCounters},UInt32),process,pmc,UInt32(sizeof(ProcessMemoryCounters)))
        catch
            0
        end
        source="Win32 K32GetProcessMemoryInfo"
        if ret==0
            ret=try
                ccall((:GetProcessMemoryInfo,"psapi"),Cint,
                      (Ptr{Cvoid},Ref{ProcessMemoryCounters},UInt32),process,pmc,UInt32(sizeof(ProcessMemoryCounters)))
            catch
                0
            end
            source="Win32 GetProcessMemoryInfo(psapi)"
        end
        ret==0 && return (current=nothing,peak=nothing,
                          current_source="$source:WorkingSetSize failed",
                          peak_source="$source:PeakWorkingSetSize failed")
        return (current=pmc[].WorkingSetSize,peak=pmc[].PeakWorkingSetSize,
                current_source="$source:WorkingSetSize",
                peak_source="$source:PeakWorkingSetSize")
    catch
        return (current=nothing,peak=nothing,
                current_source="$source:WorkingSetSize query failed",
                peak_source="$source:PeakWorkingSetSize query failed")
    end
end

function _os_rss_measurements()
    if Sys.islinux()
        raw=_linux_rss_measurements()
        return (current_rss=_memory_measurement(:current_rss,_normalize_native_bytes(raw.current),raw.current_source),
                peak_rss=_memory_measurement(:peak_rss,_normalize_native_bytes(raw.peak),raw.peak_source))
    elseif Sys.iswindows()
        raw=_windows_rss_measurements()
        return (current_rss=_memory_measurement(:current_rss,_normalize_native_bytes(raw.current),raw.current_source),
                peak_rss=_memory_measurement(:peak_rss,_normalize_native_bytes(raw.peak),raw.peak_source))
    end
    os_name=Sys.isapple() ? "macOS" : Sys.isbsd() ? "BSD" : string(Sys.KERNEL)
    (current_rss=_memory_measurement(:current_rss,missing,"unsupported OS ($os_name): current RSS source unavailable"),
     peak_rss=_memory_measurement(:peak_rss,missing,"unsupported OS ($os_name): OS peak RSS source unavailable"))
end

"""Return current RSS, OS peak RSS, and Julia live-heap measurements.

Each item has `value` in bytes, `unit`, `source`, `kind`, and `available`.
Unavailable OS values use `missing` and `available=false`; Julia heap is never
used as an RSS fallback. Linux peak RSS is procfs `VmHWM`; Windows peak RSS is
the process `PeakWorkingSetSize` high-water counter.
"""
function memory_measurements()
    os=_os_rss_measurements()
    heap=_julia_heap_measurement()
    (current_rss=os.current_rss,peak_rss=os.peak_rss,julia_heap=heap)
end

function _julia_heap_measurement()
    try
        _memory_measurement(:julia_live_heap,Int64(Base.gc_live_bytes()),"Julia Base.gc_live_bytes()")
    catch
        _memory_measurement(:julia_live_heap,missing,"Julia Base.gc_live_bytes() unavailable")
    end
end

"""Return one memory measurement by kind (`:current_rss`, `:peak_rss`, or `:julia_heap`)."""
function memory_measurement(kind::Symbol)
    if kind===:current_rss || kind===:peak_rss
        measurements=_os_rss_measurements()
        return kind===:current_rss ? measurements.current_rss : measurements.peak_rss
    end
    kind in (:julia_heap,:julia_live_heap) && return _julia_heap_measurement()
    _memory_measurement(kind,missing,"unsupported measurement kind")
end

"""Compatibility query in GiB; returns `NaN` when true current RSS is unavailable."""
function get_proc_rss_gib()::Float64
    measurement=memory_measurement(:current_rss)
    measurement.available ? Float64(measurement.value)/(1024.0^3) : NaN
end

function _format_memory_measurement_gib(measurement::MemoryMeasurement)
    measurement.available ? "$(round(Float64(measurement.value)/(1024.0^3),digits=3)) GiB [$(measurement.source)]" :
        "unavailable [$(measurement.source)]"
end

function _memory_delta_gib(before::MemoryMeasurement,after::MemoryMeasurement)
    before.available && after.available || return "unavailable"
    "$(round((Float64(before.value)-Float64(after.value))/(1024.0^3),digits=3)) GiB"
end

function sync_purge_memory!(stage_name::String="Stage"; wait_seconds::Float64=0.0, verbose::Bool=true)::Float64
    before=memory_measurements()
    t0 = time()
    # Break task-owned workspace references before asking GC to reclaim them.
    clear_workspace_caches!()
    GC.gc(true)
    if Sys.islinux()
        try
            ccall(:malloc_trim, Cint, (Cint,), 0)
        catch
        end
    end
    # Note: sleep(wait_seconds) is completely eliminated as an anti-pattern
    elapsed = round(time() - t0, digits=4)
    after=memory_measurements()
    if verbose
        println("\n[++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++]")
        println("⚾⸏ [Memory Sync Barrier | $stage_name]")
        println("   Duration: $(elapsed)s")
        println("   Current RSS: $(_format_memory_measurement_gib(before.current_rss)) -> $(_format_memory_measurement_gib(after.current_rss)) (delta: $(_memory_delta_gib(before.current_rss,after.current_rss)))")
        println("   OS peak RSS (high-water): $(_format_memory_measurement_gib(before.peak_rss)) -> $(_format_memory_measurement_gib(after.peak_rss))")
        println("   Julia live heap: $(_format_memory_measurement_gib(before.julia_heap)) -> $(_format_memory_measurement_gib(after.julia_heap))")
        println("[++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++]\n")
    end
    after.current_rss.available ? Float64(after.current_rss.value)/(1024.0^3) : NaN
end

mutable struct PhaseGovernor
    current_phase::ComputePhase
    registered_caches::Vector{ScopedShardCache}
    registered_adapters::Vector{AbstractSectorAdapter}
    auto_gc::Bool
    PhaseGovernor(auto_gc::Bool=true) = new(PHASE_SETUP, ScopedShardCache[], AbstractSectorAdapter[], auto_gc)
end

function enter_phase!(gov::PhaseGovernor, new_phase::ComputePhase)
    gov.current_phase = new_phase
    if new_phase == PHASE_SOLVE
        for adapter in gov.registered_adapters
            strip_transients!(adapter)
        end
        for cache in gov.registered_caches
            evict_all!(cache)
        end
        if gov.auto_gc
            sync_purge_memory!("Enter Phase Solve"; verbose=true)
        end
    elseif new_phase == PHASE_TEARDOWN
        empty!(gov.registered_adapters)
        for cache in gov.registered_caches
            evict_all!(cache)
        end
        empty!(gov.registered_caches)
        if gov.auto_gc
            sync_purge_memory!("Enter Phase Teardown"; verbose=true)
        end
    end
    gov.current_phase
end

function with_phase(f::Function, gov::PhaseGovernor, phase::ComputePhase)
    old = gov.current_phase
    enter_phase!(gov, phase)
    try
        return f()
    finally
        enter_phase!(gov, old)
    end
end

end # module MemoryGovernance
