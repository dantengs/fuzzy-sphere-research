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

# A transition block is identified by every input that can change its entries:
# the sector and tower quantum numbers, both complete cluster layout shapes,
# the transition kind, and (for densities) rank and active leaf. These keys are
# local to a single build; there is deliberately no process-wide block cache.
const TransitionBlockKey = Tuple{NTuple{6,Int},NTuple{4,Int},NTuple{4,Int},Symbol,Int,Symbol}

struct BlockTaskSpec
    out_group::Int
    in_group::Int
    coefficient::Float64
    R13::Int # positive = local/canonical block key id; negative = -(identity dimension + 1)
    R24::Int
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
Base.length(s::BlockLazySector) = s.dim
Base.size(s::BlockLazySector) = (s.dim,)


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

function _transition_block_key(lazy::LazyFourSector, outlayout::ClusterLayout,
                               inlayout::ClusterLayout, kind::Symbol;
                               lam::Int=0, active::Symbol=:a)
    sector=(lazy.N,lazy.q1,lazy.q2,lazy.two_L,lazy.tower.N,lazy.tower.two_j)
    out=(outlayout.key...,outlayout.dim)
    input=(inlayout.key...,inlayout.dim)
    (sector,out,input,kind,lam,active)::TransitionBlockKey
end

_layout_key(key::NTuple{4,Int})=(key[1],key[2],key[3])

function _assemble_transition_block(lazy::LazyFourSector, layouts, key::TransitionBlockKey)
    _,outkey,inkey,kind,lam,active=key
    assemble_transition_block(lazy,layouts[_layout_key(outkey)],layouts[_layout_key(inkey)],kind;
                              lam=lam,active=active)
end

"""Build one readonly canonical matrix per distinct block key.

Workers write only their assigned result-vector slot. The canonical `Dict` is
created and populated after the thread barrier on the caller task, so it is
never concurrently mutated. Returned matrices are shared by reference among
the task specs and treated as immutable during operator execution.
"""
function _canonical_transition_block_table(build::Function, keys::AbstractVector{TransitionBlockKey})
    unique_keys=unique(keys)
    matrices=Vector{Matrix{Float64}}(undef,length(unique_keys))
    Threads.@threads :dynamic for i in eachindex(unique_keys)
        matrices[i]=build(unique_keys[i])
    end
    table=Dict{TransitionBlockKey,Matrix{Float64}}()
    sizehint!(table,length(unique_keys))
    for i in eachindex(unique_keys)
        table[unique_keys[i]]=matrices[i]
    end
    table
end

function _local_transition_block_ref!(keys::Vector{TransitionBlockKey},
                                      lookup::Dict{TransitionBlockKey,Int},
                                      lazy::LazyFourSector, layouts,
                                      outkey::NTuple{3,Int}, inkey::NTuple{3,Int}, kind::Symbol;
                                      lam::Int=0, active::Symbol=:a)
    key=_transition_block_key(lazy,layouts[outkey],layouts[inkey],kind;lam=lam,active=active)
    get!(lookup,key) do
        push!(keys,key)
        length(keys)
    end
end

_identity_block_ref(dim::Int)=-(dim+1)
_is_identity_block_ref(ref::Int)=ref<0
_identity_block_dim(ref::Int)=-ref-1

function _merge_chunk_transition_keys(chunk_keys::Vector{Vector{TransitionBlockKey}})
    keys=TransitionBlockKey[]
    lookup=Dict{TransitionBlockKey,Int}()
    remaps=Vector{Vector{Int}}(undef,length(chunk_keys))
    for cid in eachindex(chunk_keys)
        local_keys=chunk_keys[cid]
        remap=Vector{Int}(undef,length(local_keys))
        for local_id in eachindex(local_keys)
            key=local_keys[local_id]
            remap[local_id]=get!(lookup,key) do
                push!(keys,key)
                length(keys)
            end
        end
        remaps[cid]=remap
    end
    empty!(lookup)
    keys,remaps
end

function _merge_chunk_task_specs(chunks::Vector{Vector{BlockTaskSpec}}, remaps::Vector{Vector{Int}})
    specs=BlockTaskSpec[]
    sizehint!(specs,sum(length, chunks))
    for cid in eachindex(chunks), spec in chunks[cid]
        r13=spec.R13>0 ? remaps[cid][spec.R13] : spec.R13
        r24=spec.R24>0 ? remaps[cid][spec.R24] : spec.R24
        push!(specs,BlockTaskSpec(spec.out_group,spec.in_group,spec.coefficient,r13,r24))
    end
    specs
end

function _primary_block_ref(spec::BlockTaskSpec)
    spec.R13>0 && return spec.R13
    spec.R24>0 && return spec.R24
    error("block task spec must contain at least one transition matrix")
end

function _block_ref_nonzero(ref::Int, table, keys::Vector{TransitionBlockKey})
    _is_identity_block_ref(ref) && return true
    matrix=table[keys[ref]]
    !isempty(matrix) && maximum(abs,matrix)>1e-14
end

function _active_task_specs(specs::Vector{BlockTaskSpec}, table, keys::Vector{TransitionBlockKey})
    active=BlockTaskSpec[]
    sizehint!(active,length(specs))
    for spec in specs
        _block_ref_nonzero(_primary_block_ref(spec),table,keys) && push!(active,spec)
    end
    active
end

function _materialize_block_tasks(specs::Vector{BlockTaskSpec}, table,
                                  keys::Vector{TransitionBlockKey}, identities)
    tasks=BlockTask[]
    sizehint!(tasks,length(specs))
    for spec in specs
        _block_ref_nonzero(spec.R13,table,keys) || continue
        _block_ref_nonzero(spec.R24,table,keys) || continue
        R13=_is_identity_block_ref(spec.R13) ? identities[_identity_block_dim(spec.R13)] : table[keys[spec.R13]]
        R24=_is_identity_block_ref(spec.R24) ? identities[_identity_block_dim(spec.R24)] : table[keys[spec.R24]]
        push!(tasks,BlockTask(spec.out_group,spec.in_group,spec.coefficient,R13,R24))
    end
    tasks
end

function _canonical_transition_blocks(lazy::LazyFourSector, layouts,
                                      keys::Vector{TransitionBlockKey},
                                      spec_lists::Vector{BlockTaskSpec}...)
    primary_key_ids=Set{Int}()
    for specs in spec_lists, spec in specs
        push!(primary_key_ids,_primary_block_ref(spec))
    end
    primary_keys=TransitionBlockKey[keys[id] for id in sort!(collect(primary_key_ids))]
    table=_canonical_transition_block_table(primary_keys) do key
        _assemble_transition_block(lazy,layouts,key)
    end

    # Apply the former R13/R24 short-circuit in two stages: no secondary block
    # is assembled until its primary matrix has survived the nonzero check.
    secondary_key_ids=Set{Int}()
    for specs in spec_lists, spec in specs
        _block_ref_nonzero(_primary_block_ref(spec),table,keys) || continue
        for ref in (spec.R13,spec.R24)
            ref>0 || continue
            haskey(table,keys[ref]) || push!(secondary_key_ids,ref)
        end
    end
    secondary_keys=TransitionBlockKey[keys[id] for id in sort!(collect(secondary_key_ids))]
    secondary=_canonical_transition_block_table(secondary_keys) do key
        _assemble_transition_block(lazy,layouts,key)
    end
    merge!(table,secondary) # serial merge after workers have completed
    empty!(secondary)
    table
end

function build_block_lazy_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N),strip_transients::Bool=true)
    two_L>=0 && iseven(two_L) || throw(ArgumentError("half-filled four-flavour sectors require nonnegative integer L (even two_L)"))
    lazy=build_lazy_sector(N;two_L=two_L,q1=q1,q2=q2,tower)
    layouts=build_cluster_layouts(lazy.channels)
    groups,group_lookup=build_coupled_groups(lazy.channels,layouts)
    by_occupation=Dict{NTuple{4,Int},Vector{Int}}()
    for (index,g) in enumerate(groups)
        occ=(g.key[1],g.key[2],g.key[3],g.key[4])
        push!(get!(() -> Int[],by_occupation,occ),index)
    end
    # Zero-allocation shared identity singletons: compute dims without huge arrays
    dims_set = Set{Int}()
    for g in groups
        push!(dims_set, g.dim13)
        push!(dims_set, g.dim24)
    end
    identities = Dict(n => Matrix{Float64}(I, n, n) for n in dims_set)
    
    active_pairs = ((:a,:a), (:a,:b), (:b,:a), (:b,:b))
    K = 2 * (N - 1)
    
    # Chunk workers own their specs exclusively; only the completed spec vectors
    # cross the barrier, and no worker mutates a shared cache or block dictionary.
    n_groups = length(groups)
    n_chunks = max(1, min(Threads.nthreads(), n_groups))
    chunk_size = cld(n_groups, n_chunks)
    
    chunk_hden_specs = [BlockTaskSpec[] for _ in 1:n_chunks]
    chunk_pairbase_specs = [BlockTaskSpec[] for _ in 1:n_chunks]
    chunk_forward_specs = [BlockTaskSpec[] for _ in 1:n_chunks]
    chunk_block_keys = [TransitionBlockKey[] for _ in 1:n_chunks]
    chunk_block_lookup = [Dict{TransitionBlockKey,Int}() for _ in 1:n_chunks]
    
    Threads.@threads for cid in 1:n_chunks
        start_idx = (cid - 1) * chunk_size + 1
        end_idx = min(cid * chunk_size, n_groups)
        start_idx > end_idx && continue
        
        for ii in start_idx:end_idx
            i = groups[ii]
            P13 = _local_transition_block_ref!(chunk_block_keys[cid],chunk_block_lookup[cid],lazy,layouts,
                                                i.cluster13_key,i.cluster13_key,:pair_scalar)
            push!(chunk_hden_specs[cid],BlockTaskSpec(ii,ii,2.0,P13,_identity_block_ref(i.dim24)))
            push!(chunk_pairbase_specs[cid],BlockTaskSpec(ii,ii,1.0,P13,_identity_block_ref(i.dim24)))
            P24 = _local_transition_block_ref!(chunk_block_keys[cid],chunk_block_lookup[cid],lazy,layouts,
                                                i.cluster24_key,i.cluster24_key,:pair_scalar)
            push!(chunk_hden_specs[cid],BlockTaskSpec(ii,ii,2.0,_identity_block_ref(i.dim13),P24))
            push!(chunk_pairbase_specs[cid],BlockTaskSpec(ii,ii,1.0,_identity_block_ref(i.dim13),P24))

            occupation = (i.key[1], i.key[2], i.key[3], i.key[4])
            for oi in get(by_occupation, occupation, Int[])
                o = groups[oi]
                for (a13, a24) in active_pairs, (lam, p) in lazy.pandya
                    coefficient = p * scalar_coef(o.key[5], o.key[6], i.key[5], i.key[6], two_L, lam)
                    abs(coefficient) > 1e-15 || continue
                    R13 = _local_transition_block_ref!(chunk_block_keys[cid],chunk_block_lookup[cid],lazy,layouts,
                                                        o.cluster13_key,i.cluster13_key,:density;lam=lam,active=a13)
                    R24 = _local_transition_block_ref!(chunk_block_keys[cid],chunk_block_lookup[cid],lazy,layouts,
                                                        o.cluster24_key,i.cluster24_key,:density;lam=lam,active=a24)
                    push!(chunk_hden_specs[cid],BlockTaskSpec(oi,ii,coefficient,R13,R24))
                end
            end

            target = (i.key[1] + 1, i.key[2] + 1, i.key[3] - 1, i.key[4] - 1)
            for oi in get(by_occupation, target, Int[])
                o = groups[oi]
                coefficient = phase(div(K, 2)) * scalar_coef(o.key[5], o.key[6], i.key[5], i.key[6], two_L, K)
                abs(coefficient) > 1e-15 || continue
                R13 = _local_transition_block_ref!(chunk_block_keys[cid],chunk_block_lookup[cid],lazy,layouts,
                                                    o.cluster13_key,i.cluster13_key,:create)
                R24 = _local_transition_block_ref!(chunk_block_keys[cid],chunk_block_lookup[cid],lazy,layouts,
                                                    o.cluster24_key,i.cluster24_key,:annih)
                push!(chunk_forward_specs[cid],BlockTaskSpec(oi,ii,coefficient,R13,R24))
            end
        end
    end
    
    # Chunk workers own only task specifications. A single canonical table is
    # then built after the chunk barrier and shared by reference across every
    # emitted task, including tasks that originated in different chunks.
    canonical_keys,chunk_remaps=_merge_chunk_transition_keys(chunk_block_keys)
    hden_specs=_merge_chunk_task_specs(chunk_hden_specs,chunk_remaps)
    pairbase_specs=_merge_chunk_task_specs(chunk_pairbase_specs,chunk_remaps)
    forward_specs=_merge_chunk_task_specs(chunk_forward_specs,chunk_remaps)
    for cid in 1:n_chunks
        empty!(chunk_block_keys[cid]); empty!(chunk_block_lookup[cid])
        empty!(chunk_hden_specs[cid]); empty!(chunk_pairbase_specs[cid]); empty!(chunk_forward_specs[cid])
        empty!(chunk_remaps[cid])
    end
    canonical_blocks=_canonical_transition_blocks(lazy,layouts,canonical_keys,
                                                   hden_specs,pairbase_specs,forward_specs)
    hden=_materialize_block_tasks(_active_task_specs(hden_specs,canonical_blocks,canonical_keys),canonical_blocks,canonical_keys,identities)
    pairbase=_materialize_block_tasks(_active_task_specs(pairbase_specs,canonical_blocks,canonical_keys),canonical_blocks,canonical_keys,identities)
    forward=_materialize_block_tasks(_active_task_specs(forward_specs,canonical_blocks,canonical_keys),canonical_blocks,canonical_keys,identities)
    # The build table is temporary ownership. Returned BlockTasks keep the one
    # canonical matrix reference needed for execution; no table survives build.
    empty!(canonical_blocks); empty!(canonical_keys)
    empty!(hden_specs); empty!(pairbase_specs); empty!(forward_specs)
    
    final_lazy = if strip_transients
        LazyFourSector(lazy.N, lazy.q1, lazy.q2, lazy.two_L, lazy.dim, lazy.tower, lazy.channels, lazy.lookup, LazyTransitionTables(Dict(), Dict(), Dict(), Dict()), lazy.pandya, lazy.identity_cache, lazy.pandya_residual)
    else
        lazy # Preserved original verbatim sector for rollback and forensic audit
    end
    BlockLazySector(N,q1,q2,two_L,lazy.dim,lazy.channels,groups,hden,pairbase,forward,final_lazy)
end


