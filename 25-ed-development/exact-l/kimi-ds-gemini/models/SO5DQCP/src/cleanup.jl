function clear_atomic_caches!(t::Tower=Tower(0))
    # Acquire every shard lock in a stable order to make this an atomic cache
    # boundary with respect to pair-create prefill. Keeping locks until every
    # shard is empty prevents a writer to an already-cleared shard from
    # repopulating it while later shards are still being cleared.
    locked=Int[]
    try
        for i in eachindex(_PAIR_CREATE_LOCKS)
            lock(_PAIR_CREATE_LOCKS[i])
            push!(locked,i)
        end
        for shard in _PAIR_CREATE_SHARDS
            empty!(shard)
        end
    finally
        for i in reverse(locked)
            unlock(_PAIR_CREATE_LOCKS[i])
        end
    end
    GC.gc(false)
    nothing
end
export clear_atomic_caches!
