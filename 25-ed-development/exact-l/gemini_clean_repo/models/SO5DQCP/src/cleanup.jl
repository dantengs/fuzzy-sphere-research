function clear_atomic_caches!(t::Tower=Tower(0))
    for shard in _PAIR_CREATE_SHARDS
        empty!(shard)
    end
    GC.gc(false)
end
export clear_atomic_caches!
