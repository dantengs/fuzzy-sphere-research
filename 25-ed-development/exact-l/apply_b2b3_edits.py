import io, sys

path = r"X:\research\fuzzy-sphere-physics-core-kimi\models\O5Vector\src\exact_l.jl"
src = io.open(path, "r", encoding="utf-8", newline="").read()

edits = []

# R1: hw comment
edits.append((
"""# _hw_value is the pure per-n computation; hw memoizes it. The split lets the
# parallel assembly prewarm missing n in private storages before workers read.
""",
"""# _hw_value is the pure per-n computation; hw memoizes it. The split lets the
# parallel assembly prewarm missing n through the bounded-concurrency sharded
# fill before workers read the shared cache.
"""))

# R2: replace private per-worker fill with sharded locked fill
edits.append((
"""# Each worker computes an independent subset of items into a private
# dictionary; the shared cache is merged only after the @sync barrier, so no
# shared dictionary is mutated while other workers are reading it.
function _private_parallel_fill!(merge_into::Dict,compute,items::Vector,workers::Int)
    storages=[Dict{Any,Any}() for _ in 1:workers]
    @sync for worker in 1:workers
        Threads.@spawn for i in worker:workers:length(items)
            item=items[i]
            storages[worker][item]=compute(item)
        end
    end
    for storage in storages
        merge!(merge_into,storage)
    end
    merge_into
end
""",
"""# B2 shared prefill: workers compute items independently and insert results
# into 64 lock-protected shard dictionaries (one lock per shard, following
# SO5DQCP/src/channels.jl::_PAIR_CREATE_SHARDS), with concurrency capped at 8,
# so the live prefill footprint is one result set plus a few in-flight
# computations and never grows with the worker count. After the barrier the
# shards are drained serially into the shared cache, freeing each shard as it
# is merged; the assembly loop afterwards only reads the shared cache, and no
# shared dictionary is mutated while other workers are reading it.
const _PREFILL_SHARDS=64
function _shared_parallel_fill!(merge_into::Dict,compute,items::Vector,workers::Int)
    shards=[Dict{keytype(merge_into),valtype(merge_into)}() for _ in 1:_PREFILL_SHARDS]
    locks=[ReentrantLock() for _ in 1:_PREFILL_SHARDS]
    concurrency=min(workers,8,length(items))
    @sync for worker in 1:concurrency
        Threads.@spawn for i in worker:concurrency:length(items)
            item=items[i]
            value=compute(item)
            shard=Int(hash(item)%_PREFILL_SHARDS)+1
            lock(locks[shard]) do
                shards[shard][item]=value
            end
        end
    end
    sizehint!(merge_into,length(merge_into)+length(items))
    for storage in shards
        for (item,value) in storage
            merge_into[item]=value
        end
        empty!(storage)
    end
    merge_into
end
"""))

# R3: hw prefill comment
edits.append((
"""    # Tower (hw) caches must be complete before workers start; missing n are
    # computed in private storages and merged. This must precede the local RME
    # fill because stretched()/block_operator() read hw and blocks.
""",
"""    # Tower (hw) caches must be complete before workers start; missing n are
    # computed through the bounded-concurrency sharded fill. This must precede
    # the local RME fill because stretched()/block_operator() read hw/blocks.
"""))

# R4: call sites
edits.append((
"            _private_parallel_fill!(orb.hw,n->_hw_value(orb,n),missing_hw,workers)\n",
"            _shared_parallel_fill!(orb.hw,n->_hw_value(orb,n),missing_hw,workers)\n"))
edits.append((
"        _private_parallel_fill!(orb.rmes,key->_local_rme_value(orb,key...),keylist,workers)\n",
"        _shared_parallel_fill!(orb.rmes,key->_local_rme_value(orb,key...),keylist,workers)\n"))

# R5: streaming CSC assembly output
edits.append((
"""    triplets=Vector{Tuple{Vector{Int},Vector{Int},Vector{ComplexF64}}}(undef,blocks)
    caches=[AssemblyNodeCache(cache,Dict{NTuple{9,Int},Float64}()) for _ in 1:workers]
    # Tasks own disjoint column blocks and caches even if a task migrates between
    # Julia threads. No atomics, shared output accumulation, or full Orbit copies.
    @sync for worker in 1:workers
        Threads.@spawn begin
            for block in worker:workers:blocks
                columns=bounds[block]:bounds[block+1]-1
                triplets[block]=assemble_columns(orb,caches[worker],source,target,
                    channels,Li,Lo,cgweight,columns,diagonal,constants,localpairs)
            end
        end
    end
    # Only after every read has finished can the reusable context cache grow.
    for localcache in caches
        merge!(cache,localcache.added)
    end
    # Disjoint column blocks: offset each block's local column indices back to
    # global ones, concatenate triplets and build one sparse matrix instead of
    # per-block sparse() plus hcat. Pre-size the concatenation and offset the
    # columns in place to avoid one full-size temporary vector per block.
    total=0
    for t in triplets
        total+=length(t[1])
    end
    rows=Int[];cols=Int[];vals=ComplexF64[]
    sizehint!(rows,total);sizehint!(cols,total);sizehint!(vals,total)
    for b in eachindex(triplets)
        blockrows,blockcols,blockvals=triplets[b]
        offset=bounds[b]-1
        base=length(cols)
        append!(rows,blockrows)
        append!(cols,blockcols)
        append!(vals,blockvals)
        @inbounds for i in base+1:length(cols)
            cols[i]+=offset
        end
    end
    A=sparse(rows,cols,vals,length(target),length(source));droptol!(A,1e-13);A
end
""",
"""    columnblocks=Vector{SparseMatrixCSC{ComplexF64,Int}}(undef,blocks)
    caches=[AssemblyNodeCache(cache,Dict{NTuple{9,Int},Float64}()) for _ in 1:workers]
    # Tasks own disjoint column blocks and caches even if a task migrates between
    # Julia threads. No atomics, shared output accumulation, or full Orbit copies.
    # B3 streaming output: each block's raw triplets are compressed to CSC
    # (duplicates summed, sub-tolerance entries dropped) as soon as the block
    # finishes, so the peak output footprint is the final matrix plus one
    # block of triplets per worker instead of the full COO triplet set.
    @sync for worker in 1:workers
        Threads.@spawn begin
            for block in worker:workers:blocks
                columns=bounds[block]:bounds[block+1]-1
                rows,cols,vals=assemble_columns(orb,caches[worker],source,target,
                    channels,Li,Lo,cgweight,columns,diagonal,constants,localpairs)
                columnblocks[block]=droptol!(sparse(rows,cols,vals,length(target),length(columns)),1e-13)
            end
        end
    end
    # Only after every read has finished can the reusable context cache grow.
    for localcache in caches
        merge!(cache,localcache.added)
    end
    # Disjoint column blocks already in canonical CSC: duplicate summation and
    # droptol! are column-local, so concatenating colptr/rowval/nzval in block
    # order reproduces the previous single sparse()+droptol! matrix exactly,
    # with a single full-size copy of the compressed arrays.
    total=0
    for A in columnblocks
        total+=nnz(A)
    end
    colptr=Vector{Int}(undef,length(source)+1)
    rowval=Vector{Int}(undef,total)
    nzval=Vector{ComplexF64}(undef,total)
    colptr[1]=1
    col=1; position=1
    for A in columnblocks
        blockptr=getcolptr(A)
        @inbounds for j in 1:length(blockptr)-1
            colptr[col+1]=colptr[col]+(blockptr[j+1]-blockptr[j])
            col+=1
        end
        blocknnz=nnz(A)
        copyto!(rowval,position,rowvals(A),1,blocknnz)
        copyto!(nzval,position,nonzeros(A),1,blocknnz)
        position+=blocknnz
    end
    SparseMatrixCSC(length(target),length(source),colptr,rowval,nzval)
end
"""))

for i,(old,new) in enumerate(edits,1):
    n = src.count(old)
    if n != 1:
        print(f"EDIT {i}: anchor found {n} times, aborting"); sys.exit(1)
    src = src.replace(old,new)

io.open(path,"w",encoding="utf-8",newline="").write(src)
print("all edits applied; new length", len(src))
