# -*- coding: utf-8 -*-
"""Apply the O5 arena-assembly patch to exact_l.jl (exact literal replacements)."""
import io, sys

PATH = r"X:\research\fuzzy-sphere-physics-core-kimi\models\O5Vector\src\exact_l.jl"
text = io.open(PATH, encoding="utf-8", newline="").read()
assert "\r" not in text

def rep(old, new, tag):
    global text
    n = text.count(old)
    if n != 1:
        print(f"FAIL {tag}: found {n} occurrences"); sys.exit(1)
    text = text.replace(old, new)
    print(f"ok {tag}")

# R1: include arena.jl + Orbit arena pool field
rep("""const _RMECache=Dict{_RMEKey,Union{Nothing,Matrix{Float64}}}
mutable struct Orbit
    N::Int
    two_j::Int
    blocks::Dict{Int,Dict{Int,Vector{Int}}}
    hw::Dict{Int,Dict{Int,Matrix{Float64}}}
    rmes::_RMECache
    components::Dict{Any,Matrix{Float64}}
end
Orbit(N)=Orbit(N,N-1,Dict{Int,Dict{Int,Vector{Int}}}(),
              Dict{Int,Dict{Int,Matrix{Float64}}}(),_RMECache(),Dict{Any,Matrix{Float64}}())""",
"""const _RMECache=Dict{_RMEKey,Union{Nothing,Matrix{Float64}}}

# Arena buffers for the assembly hot path (defined in arena.jl): one
# ColumnArena per worker, owned by the Orbit and reused across column blocks
# and operator assemblies.
include("arena.jl")

mutable struct Orbit
    N::Int
    two_j::Int
    blocks::Dict{Int,Dict{Int,Vector{Int}}}
    hw::Dict{Int,Dict{Int,Matrix{Float64}}}
    rmes::_RMECache
    components::Dict{Any,Matrix{Float64}}
    arenas::Vector{ColumnArena}
end
Orbit(N)=Orbit(N,N-1,Dict{Int,Dict{Int,Vector{Int}}}(),
              Dict{Int,Dict{Int,Matrix{Float64}}}(),_RMECache(),Dict{Any,Matrix{Float64}}(),
              ColumnArena[])""", "R1 orbit")

# R2: closure-free node_factor
rep("""function node_factor(cache,a,b,c,d,e,f,g,h,i)
    get!(cache,(a,b,c,d,e,f,g,h,i)) do
        sqrt((c+1.)*(i+1.)*(f+1.))*ninej(a,b,c,d,e,f,g,h,i)
    end
end""",
"""function node_factor(cache,a,b,c,d,e,f,g,h,i)
    # Closure-free miss handling: the get!/do-block form allocates a closure
    # on every lookup, which dominated assembly churn at large N.
    key=(a,b,c,d,e,f,g,h,i)
    value=get(cache,key,nothing)
    value===nothing || return value
    value=sqrt((c+1.)*(i+1.)*(f+1.))*ninej(a,b,c,d,e,f,g,h,i)
    cache[key]=value
    value
end""", "R2 node_factor")

# R3: closure-free parallel chunk index build
rep("""                for active in actives
                    table=_IndexTable()
                    for i in bounds[c]:bounds[c+1]-1
                        out=target[i]
                        push!(get!(() -> Int[],table,(out.occupation,signature(out,active))),i)
                    end
                    local_indices[active]=table
                end""",
"""                for active in actives
                    table=_IndexTable()
                    for i in bounds[c]:bounds[c+1]-1
                        out=target[i]
                        key=(out.occupation,signature(out,active))
                        vec=get(table,key,nothing)
                        vec===nothing ? (table[key]=[i]) : push!(vec,i)
                    end
                    local_indices[active]=table
                end""", "R3 chunk build")

# R4: closure-free chunk merge (adopt chunk vectors; partials are discarded)
rep("""            for c in 1:chunks
                for (key,vec) in partial[c][active]
                    append!(get!(() -> Int[],table,key),vec)
                end
            end""",
"""            for c in 1:chunks
                for (key,vec) in partial[c][active]
                    dst=get(table,key,nothing)
                    dst===nothing ? (table[key]=vec) : append!(dst,vec)
                end
            end""", "R4 chunk merge")

# R5: closure-free serial index build
rep("""        for active in actives
            table=_IndexTable()
            for (i,out) in enumerate(target)
                push!(get!(() -> Int[],table,(out.occupation,signature(out,active))),i)
            end
            indices[active]=table
        end""",
"""        for active in actives
            table=_IndexTable()
            for (i,out) in enumerate(target)
                key=(out.occupation,signature(out,active))
                vec=get(table,key,nothing)
                vec===nothing ? (table[key]=[i]) : push!(vec,i)
            end
            indices[active]=table
        end""", "R5 serial build")

# R6: concretely typed channel vector
rep("""    channels=map(projected.channels) do channel
        sig=channel.signature
        av=sig.active; kv=sig.kinds
        nactive=length(av)
        # Per-channel constants for the column loop: occupation deltas and the
        # JW-parity flavour mask, avoiding per-column closures and re-computation.
        deltas=ntuple(f->(i=findfirst(==(f),av);isnothing(i) ? 0 : _occupation_delta(kv[i])),6)
        jwmask=0
        for (f,k) in zip(av,kv)
            k in (:create,:annih) && (jwmask|=1<<(f-1))
        end
        _ChannelWork(channel.profiles,channel.coefficients,indices[av],
                     ntuple(f->f<=nactive ? av[f] : 0,6),
                     ntuple(f->f<=nactive ? kv[f] : :none,6),
                     nactive,deltas,jwmask)
    end""",
"""    # Concrete element type: the arena kernel iterates channels once per
    # column, so the channel vector must not be Vector{Any} (that would
    # dynamically dispatch every field access on the hot path).
    channels=[_channel_work(channel,indices[channel.signature.active]) for channel in projected.channels]""",
    "R6 channels")

io.open(PATH, "w", encoding="utf-8", newline="").write(text)
print("ALL OK")
