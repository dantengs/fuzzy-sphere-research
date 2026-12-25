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

function get_proc_rss_gib()::Float64
    if Sys.islinux()
        try
            for line in eachline("/proc/self/status")
                if startswith(line, "VmRSS:")
                    parts = split(line)
                    kb = parse(Float64, parts[2])
                    return round(kb / (1024.0 * 1024.0), digits=2)
                end
            end
        catch
        end
    end
    round((Sys.total_memory() - Sys.free_memory()) / (1024.0^3), digits=2)
end

function sync_purge_memory!(stage_name::String="Stage"; wait_seconds::Float64=2.0, verbose::Bool=true)::Float64
    rss_before = get_proc_rss_gib()
    t0 = time()
    GC.gc(true)
    GC.gc(true)
    if Sys.islinux()
        try
            ccall(:malloc_trim, Cint, (Cint,), 0)
        catch
        end
    end
    if wait_seconds > 0.0
        sleep(wait_seconds)
    end
    elapsed = round(time() - t0, digits=2)
    rss_after = get_proc_rss_gib()
    if verbose
        delta = round(rss_before - rss_after, digits=2)
        println("\n[++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++]")
        println("⚾⸏ [Memory Sync Barrier | $stage_name]")
        println("   Duration: $(elapsed)s | RSS Before: $(rss_before) GiB -> RSS After: $(rss_after) GiB (Net freed: $(delta) GiB)")
        println("[++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++]\n")
    end
    return rss_after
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
            sync_purge_memory!("Enter Phase Solve"; wait_seconds=2.0, verbose=true)
        end
    elseif new_phase == PHASE_TEARDOWN
        empty!(gov.registered_adapters)
        for cache in gov.registered_caches
            evict_all!(cache)
        end
        empty!(gov.registered_caches)
        if gov.auto_gc
            sync_purge_memory!("Enter Phase Teardown"; wait_seconds=1.0, verbose=true)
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
