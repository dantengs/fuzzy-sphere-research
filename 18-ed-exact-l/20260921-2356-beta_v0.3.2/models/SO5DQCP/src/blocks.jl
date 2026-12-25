# Selected mathematical functions from e55410c FourTowerDQCP.jl; see docs/dqcp-migration.md.
struct ClusterLayout
    key::NTuple{3,Int}
    states::Vector{ClusterState}
    offsets::Dict{Any,Int}
    dim::Int
end

struct CoupledGroup
    key::NTuple{6,Int}
    cluster13_key::NTuple{3,Int}
    cluster24_key::NTuple{3,Int}
    placements::Vector{NTuple{3,Int}}
    dim13::Int
    dim24::Int
end

struct BlockTask
    out_group::Int
    in_group::Int
    coefficient::Float64
    R13::Matrix{Float64}
    R24::Matrix{Float64}
end

struct BlockLazySector
    N::Int; q1::Int; q2::Int; two_L::Int; dim::Int
    channels::Vector{FourChannel}
    groups::Vector{CoupledGroup}
    hden_tasks::Vector{BlockTask}
    hpair_base_tasks::Vector{BlockTask}
    transfer_forward_tasks::Vector{BlockTask}
    transition_sector::LazyFourSector
end

cluster_layout_key(c::ClusterState)=(c.na,c.nb,c.Jc)

function build_cluster_layouts(channels)
    raw=Dict{NTuple{3,Int},Dict{Any,ClusterState}}()
    for channel in channels,cluster in (cluster13(channel),cluster24(channel))
        bucket=get!(() -> Dict{Any,ClusterState}(),raw,cluster_layout_key(cluster))
        bucket[cluster_key(cluster)]=cluster
    end
    layouts=Dict{NTuple{3,Int},ClusterLayout}()
    for (key,bucket) in raw
        states=sort(collect(values(bucket));by=cluster_key)
        offsets=Dict{Any,Int}(); offset=0
        for state in states
            offsets[cluster_key(state)]=offset; offset+=state.ma*state.mb
        end
        layouts[key]=ClusterLayout(key,states,offsets,offset)
    end
    layouts
end

function build_coupled_groups(channels,layouts)
    raw=Dict{NTuple{6,Int},Vector{Int}}()
    for (index,c) in enumerate(channels)
        key=(c.n1,c.n3,c.n2,c.n4,c.two_J13,c.two_J24)
        push!(get!(() -> Int[],raw,key),index)
    end
    groups=CoupledGroup[]; lookup=Dict{NTuple{6,Int},Int}()
    for key in sort(collect(keys(raw)))
        k13=(key[1],key[2],key[5]); k24=(key[3],key[4],key[6])
        l13=layouts[k13]; l24=layouts[k24]; placements=NTuple{3,Int}[]
        for index in raw[key]
            c=channels[index]
            push!(placements,(index,l24.offsets[cluster_key(cluster24(c))],
                               l13.offsets[cluster_key(cluster13(c))]))
        end
        push!(groups,CoupledGroup(key,k13,k24,placements,l13.dim,l24.dim))
        lookup[key]=length(groups)
    end
    sum(g.dim13*g.dim24 for g in groups)==sum(channel_size,channels) ||
        error("coupled group layout is not an isometry")
    groups,lookup
end

function assemble_transition_block(lazy::LazyFourSector,outlayout::ClusterLayout,
                                   inlayout::ClusterLayout,kind::Symbol;
                                   lam::Int=0,active::Symbol=:a)
    R=zeros(outlayout.dim,inlayout.dim)
    table=lazy.transitions
    for input in inlayout.states
        transitions = kind==:pair_scalar ? table.pair_scalar[cluster_key(input)] :
            kind==:density ? table.density[(cluster_key(input),lam,active)] :
            kind==:create ? table.create[cluster_key(input)] :
            kind==:annih ? table.annih[cluster_key(input)] : error("bad transition kind")
        cin=inlayout.offsets[cluster_key(input)]
        for (output,block) in transitions
            cluster_layout_key(output)==outlayout.key || continue
            rout=outlayout.offsets[cluster_key(output)]
            R[rout+1:rout+size(block,1),cin+1:cin+size(block,2)] .+= block
        end
    end
    R
end

function build_block_lazy_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N),strip_transients::Bool=true,parallel_assembly=true)
    two_L>=0 && iseven(two_L) || throw(ArgumentError("half-filled four-flavour sectors require nonnegative integer L (even two_L)"))
    lazy=build_lazy_sector(N;two_L=two_L,q1=q1,q2=q2,tower,parallel_assembly)
    layouts=build_cluster_layouts(lazy.channels)
    groups,group_lookup=build_coupled_groups(lazy.channels,layouts)
    by_occupation=Dict{NTuple{4,Int},Vector{Int}}()
    for (index,g) in enumerate(groups)
        occ=(g.key[1],g.key[2],g.key[3],g.key[4])
        push!(get!(() -> Int[],by_occupation,occ),index)
    end
    # A mathematical block key owns one matrix. Shards preserve lazy pruning
    # while allowing unrelated unique blocks to be constructed concurrently.
    block_cache=ntuple(_->Dict{Any,Matrix{Float64}}(),32)
    block_locks=ntuple(_->ReentrantLock(),32)
    function block(outkey,inkey,kind;lam=0,active=:a)
        key=(outkey,inkey,kind,lam,active);shard=Int(mod(hash(key),UInt(32)))+1
        lock(block_locks[shard]) do
            get!(block_cache[shard],key) do
                assemble_transition_block(lazy,layouts[outkey],layouts[inkey],kind;
                                          lam=lam,active=active)
            end
        end
    end
    identities=Dict(n=>Matrix{Float64}(I,n,n)
                    for n in unique(vcat([g.dim13 for g in groups],[g.dim24 for g in groups])))
    pieces=Vector{NTuple{3,Vector{BlockTask}}}(undef,length(groups))
    active_pairs=((:a,:a),(:a,:b),(:b,:a),(:b,:b)); K=2*(N-1)
    foreach_chunk(length(groups);workers=parallel_assembly ? min(16,Threads.nthreads()) : 1,grain=1) do ii
        i=groups[ii];local hden=BlockTask[];local pairbase=BlockTask[];local forward=BlockTask[]
        P13=block(i.cluster13_key,i.cluster13_key,:pair_scalar)
        if maximum(abs,P13)>1e-14
            push!(hden,BlockTask(ii,ii,2.0,P13,identities[i.dim24]))
            push!(pairbase,BlockTask(ii,ii,1.0,P13,identities[i.dim24]))
        end
        P24=block(i.cluster24_key,i.cluster24_key,:pair_scalar)
        if maximum(abs,P24)>1e-14
            push!(hden,BlockTask(ii,ii,2.0,identities[i.dim13],P24))
            push!(pairbase,BlockTask(ii,ii,1.0,identities[i.dim13],P24))
        end

        occupation=(i.key[1],i.key[2],i.key[3],i.key[4])
        for oi in get(by_occupation,occupation,Int[])
            o=groups[oi]
            for (a13,a24) in active_pairs,(lam,p) in lazy.pandya
                R13=block(o.cluster13_key,i.cluster13_key,:density;lam=lam,active=a13)
                maximum(abs,R13)>1e-14 || continue
                R24=block(o.cluster24_key,i.cluster24_key,:density;lam=lam,active=a24)
                maximum(abs,R24)>1e-14 || continue
                coefficient=p*scalar_coef(o.key[5],o.key[6],i.key[5],i.key[6],two_L,lam)
                abs(coefficient)>1e-15 && push!(hden,BlockTask(oi,ii,coefficient,R13,R24))
            end
        end

        target=(i.key[1]+1,i.key[2]+1,i.key[3]-1,i.key[4]-1)
        for oi in get(by_occupation,target,Int[])
            o=groups[oi]
            R13=block(o.cluster13_key,i.cluster13_key,:create)
            maximum(abs,R13)>1e-14 || continue
            R24=block(o.cluster24_key,i.cluster24_key,:annih)
            maximum(abs,R24)>1e-14 || continue
            coefficient=phase(K÷2)*scalar_coef(o.key[5],o.key[6],i.key[5],i.key[6],two_L,K)
            abs(coefficient)>1e-15 && push!(forward,BlockTask(oi,ii,coefficient,R13,R24))
        end
        pieces[ii]=(hden,pairbase,forward)
    end
    hden=reduce(vcat,(p[1] for p in pieces);init=BlockTask[])
    pairbase=reduce(vcat,(p[2] for p in pieces);init=BlockTask[])
    forward=reduce(vcat,(p[3] for p in pieces);init=BlockTask[])
    if strip_transients
        # Final blocks own their factors. Keep the basis/gauge, not assembly tables.
        tower.pair_scalar_cache=Dict{Any,Matrix{Float64}}()
        tables=LazyTransitionTables((Dict{Any,Vector{ClusterTransition}}() for _ in 1:4)...)
        lazy=LazyFourSector(lazy.N,lazy.q1,lazy.q2,lazy.two_L,lazy.dim,lazy.tower,
            lazy.channels,lazy.lookup,tables,lazy.pandya,lazy.identity_cache,lazy.pandya_residual)
    end
    BlockLazySector(N,q1,q2,two_L,lazy.dim,lazy.channels,groups,hden,pairbase,forward,lazy)
end


