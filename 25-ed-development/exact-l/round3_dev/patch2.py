# -*- coding: utf-8 -*-
"""Part 2: replace assemble_columns with the arena kernel; rewrite drivers."""
import io, sys

PATH = r"X:\research\fuzzy-sphere-physics-core-kimi\models\O5Vector\src\exact_l.jl"
text = io.open(PATH, encoding="utf-8", newline="").read()

def rep(old, new, tag):
    global text
    n = text.count(old)
    if n != 1:
        print(f"FAIL {tag}: found {n} occurrences"); sys.exit(1)
    text = text.replace(old, new)
    print(f"ok {tag}")

# R7: arena fill kernel replaces triplet-producing assemble_columns
rep("""function assemble_columns(orb,cache,source,target,channels,Li,Lo,cgweight,columns,diagonal,constants,localpairs)
    rows=Int[];cols=Int[];vals=ComplexF64[]
    rmes=orb.rmes
    firstcolumn=isempty(columns) ? 1 : first(columns)
    for entry in channels
        index=entry.index
        active=entry.active; kinds=entry.kinds; nactive=entry.nactive
        deltas=entry.deltas; jwmask=entry.jwmask
        profiles=entry.profiles; coefficients=entry.coefficients
        for ii in columns
            input=source[ii]
            occ=map(+,input.occupation,deltas)
            any(n->n<0 || n>orb.N,occ) && continue
            jw=_jw_sign(input,jwmask)
            hits=get(index,(occ,signature(input,active)),_NO_HITS)
            for oo in hits
                out=target[oo]; total=0.0+0.0im
                for iprof in eachindex(profiles)
                    leaf,nodes=profiles[iprof]
                    a=angular(cache,out,input,leaf,nodes,active,Li,Lo)
                    abs(a)<1e-15 && continue
                    value=coefficients[iprof]*a
                    for t in 1:nactive
                        f=active[t]
                        R=rmes[(kinds[t],input.occupation[f],leaf[f],out.two_j[f],input.two_j[f])]
                        if R===nothing
                            value=0.0+0.0im;break
                        end
                        value*=R[out.alpha[f],input.alpha[f]]
                        abs(value)<1e-15 && break
                    end
                    total+=value
                end
                abs(total)>1e-13 || continue
                push!(rows,oo);push!(cols,ii-firstcolumn+1);push!(vals,jw*cgweight*total)
            end
        end
    end
    if !isnothing(diagonal)
        for ii in columns
            s=source[ii];j=get(diagonal,s,0);j==0 && continue
            d=constants+sum(localpairs[f]*binomial(s.occupation[f],2) for f in 1:6)
            abs(d)>1e-13 || continue
            push!(rows,j);push!(cols,ii-firstcolumn+1);push!(vals,d)
        end
    end
    # Raw triplets; the caller concatenates blocks and builds one sparse matrix.
    rows,cols,vals
end""",
"""# Arena assembly kernel shared by the serial and parallel drivers: appends
# canonical CSC entries for `columns` to arena.rows/arena.vals (starting at
# arena.filled) and writes per-column kept counts into colcounts (global
# column indexing). The value computation per (channel, column, hit, profile)
# is byte-identical to the former triplet loop; only the output staging
# changed. Per (channel, column) the index table yields ascending row hits,
# so each channel contributes one ascending scratch run per column and a
# k-way merge across runs sums duplicate rows (cross-channel and diagonal
# collisions) and applies the |v|>1e-13 cut, reproducing
# sparse()+droptol!(1e-13) column by column with no triplet vectors and no
# per-block CSC temporaries. Runs entirely on preallocated per-worker arena
# storage: after warmup the column loop performs no GC allocation.
function fill_columns!(arena::ColumnArena,orb,cache,source,target,channels::Vector{_ChannelWork},
                       Li,Lo,cgweight,columns,diagonal,constants,localpairs,colcounts)
    rmes=orb.rmes
    N=orb.N
    crows=arena.crows; cvals=arena.cvals
    runstart=arena.runstart; runend=arena.runend; heads=arena.heads
    rows=arena.rows; vals=arena.vals
    nrows=arena.filled
    @inbounds for ii in columns
        input=source[ii]
        ns=0; nr=0
        for entry in channels
            occ=map(+,input.occupation,entry.deltas)
            any(n->n<0 || n>N,occ) && continue
            hits=get(entry.index,(occ,signature(input,entry.active)),_NO_HITS)
            isempty(hits) && continue
            jw=_jw_sign(input,entry.jwmask)
            active=entry.active; kinds=entry.kinds; nactive=entry.nactive
            profiles=entry.profiles; coefficients=entry.coefficients
            rs=ns+1
            for oo in hits
                out=target[oo]; total=0.0+0.0im
                for iprof in eachindex(profiles)
                    leaf,nodes=profiles[iprof]
                    a=angular(cache,out,input,leaf,nodes,active,Li,Lo)
                    abs(a)<1e-15 && continue
                    value=coefficients[iprof]*a
                    for t in 1:nactive
                        f=active[t]
                        R=rmes[(kinds[t],input.occupation[f],leaf[f],out.two_j[f],input.two_j[f])]
                        if R===nothing
                            value=0.0+0.0im;break
                        end
                        value*=R[out.alpha[f],input.alpha[f]]
                        abs(value)<1e-15 && break
                    end
                    total+=value
                end
                if abs(total)>1e-13
                    ns+=1
                    ns>length(crows) && (grown=max(2*length(crows),256); resize!(crows,grown); resize!(cvals,grown))
                    crows[ns]=oo
                    cvals[ns]=jw*cgweight*total
                end
            end
            if ns>=rs
                nr+=1
                nr>length(runstart) && (grown=max(2*length(runstart),16); resize!(runstart,grown); resize!(runend,grown); resize!(heads,grown))
                runstart[nr]=rs; runend[nr]=ns
            end
        end
        if !isnothing(diagonal)
            j=get(diagonal,input,0)
            if j!=0
                d=constants+sum(localpairs[f]*binomial(input.occupation[f],2) for f in 1:6)
                if abs(d)>1e-13
                    ns+=1
                    ns>length(crows) && (grown=max(2*length(crows),256); resize!(crows,grown); resize!(cvals,grown))
                    crows[ns]=j
                    cvals[ns]=d
                    nr+=1
                    nr>length(runstart) && (grown=max(2*length(runstart),16); resize!(runstart,grown); resize!(runend,grown); resize!(heads,grown))
                    runstart[nr]=ns; runend[nr]=ns
                end
            end
        end
        count=0
        for k in 1:nr
            heads[k]=runstart[k]
        end
        while true
            r=typemax(Int)
            for k in 1:nr
                h=heads[k]
                h<=runend[k] && crows[h]<r && (r=crows[h])
            end
            r==typemax(Int) && break
            v=0.0+0.0im
            for k in 1:nr
                h=heads[k]
                while h<=runend[k] && crows[h]==r
                    v+=cvals[h]; h+=1
                end
                heads[k]=h
            end
            if abs(v)>1e-13
                nrows+=1
                nrows>length(rows) && (grown=max(2*length(rows),1024); resize!(rows,grown); resize!(vals,grown))
                rows[nrows]=r
                vals[nrows]=v
                count+=1
            end
        end
        colcounts[ii]=count
    end
    arena.filled=nrows
    return arena
end""", "R7 kernel")

# R7b: per-channel constants helper (used by the typed comprehension)
rep("""function assembly_inputs(orb,source,target,projected;num_th=Threads.nthreads())""",
"""# Per-channel constants for the column loop: occupation deltas and the
# JW-parity flavour mask, avoiding per-column closures and re-computation.
function _channel_work(channel,index)
    sig=channel.signature
    av=sig.active; kv=sig.kinds
    nactive=length(av)
    deltas=ntuple(f->(i=findfirst(==(f),av);isnothing(i) ? 0 : _occupation_delta(kv[i])),6)
    jwmask=0
    for (f,k) in zip(av,kv)
        k in (:create,:annih) && (jwmask|=1<<(f-1))
    end
    _ChannelWork(channel.profiles,channel.coefficients,index,
                 ntuple(f->f<=nactive ? av[f] : 0,6),
                 ntuple(f->f<=nactive ? kv[f] : :none,6),
                 nactive,deltas,jwmask)
end

function assembly_inputs(orb,source,target,projected;num_th=Threads.nthreads())""", "R7b helper")

# R8: serial driver on the arena kernel
rep("""    # The serial reference shares the parallel kernel: identical channel
    # constants, typed index tables and column loop, over the full column range.
    channels=assembly_inputs(orb,source,target,projected;num_th=1)
    diagonal=rank==0 && Li==Lo && Mi==Mo ? Dict(s=>i for (i,s) in enumerate(target)) : nothing
    rows,cols,vals=assemble_columns(orb,cache,source,target,channels,Li,Lo,cgweight,
                                    eachindex(source),diagonal,projected.constants,projected.localpairs)
    A=sparse(rows,cols,vals,length(target),length(source));droptol!(A,1e-13);A
end""",
"""    # The serial reference shares the parallel arena kernel: identical channel
    # constants, typed index tables and column loop, over the full column range.
    channels=assembly_inputs(orb,source,target,projected;num_th=1)
    diagonal=rank==0 && Li==Lo && Mi==Mo ? Dict(s=>i for (i,s) in enumerate(target)) : nothing
    arena=worker_arenas!(orb,1)[1]
    arena.filled=0
    colcounts=Vector{Int}(undef,length(source))
    fill_columns!(arena,orb,cache,source,target,channels,Li,Lo,cgweight,
                  eachindex(source),diagonal,projected.constants,projected.localpairs,colcounts)
    _arena_to_csc(arena,colcounts,length(target),length(source),1,1)
end""", "R8 serial")

# R9: parallel driver: arena fill + global prefix sum + parallel block copy
rep("""    workers=min(num_th,Threads.nthreads(),length(source))
    blocks=min(length(source),4workers)
    bounds=[fld(i*length(source),blocks)+1 for i in 0:blocks]
    columnblocks=Vector{SparseMatrixCSC{ComplexF64,Int}}(undef,blocks)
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
        blockptr=A.colptr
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
end""",
"""    workers=min(num_th,Threads.nthreads(),length(source))
    blocks=min(length(source),4workers)
    bounds=[fld(i*length(source),blocks)+1 for i in 0:blocks]
    colcounts=Vector{Int}(undef,length(source))
    arenas=worker_arenas!(orb,workers)
    for arena in arenas
        arena.filled=0
    end
    blockstart=Vector{Int}(undef,blocks)
    blocknnz=Vector{Int}(undef,blocks)
    caches=[AssemblyNodeCache(cache,Dict{NTuple{9,Int},Float64}()) for _ in 1:workers]
    # Tasks own disjoint column blocks, arenas and caches even if a task
    # migrates between Julia threads. No atomics, shared output accumulation,
    # or full Orbit copies. Arena output: each worker appends canonical CSC
    # content (duplicates summed, |v|>1e-13 kept) for its blocks into its own
    # reusable arena, so the hot path performs no triplet or per-block
    # sparse()/droptol! allocations at all.
    @sync for worker in 1:workers
        Threads.@spawn begin
            arena=arenas[worker]
            for block in worker:workers:blocks
                columns=bounds[block]:bounds[block+1]-1
                blockstart[block]=arena.filled+1
                fill_columns!(arena,orb,caches[worker],source,target,
                    channels,Li,Lo,cgweight,columns,diagonal,constants,localpairs,colcounts)
                blocknnz[block]=arena.filled-blockstart[block]+1
            end
        end
    end
    # Only after every read has finished can the reusable context cache grow.
    for localcache in caches
        merge!(cache,localcache.added)
    end
    # Duplicate summation and the tolerance cut are column-local, so the
    # global CSC layout is the prefix sum of the per-column counts; each
    # block's contiguous arena segment then lands at its column offset,
    # reproducing the previous sparse()+droptol! concatenation semantics
    # with a single full-size copy. Copy destinations are disjoint, so the
    # copy parallelises over the same worker stride.
    colptr=Vector{Int}(undef,length(source)+1)
    colptr[1]=1
    @inbounds for i in 1:length(source)
        colptr[i+1]=colptr[i]+colcounts[i]
    end
    rowval=Vector{Int}(undef,colptr[end]-1)
    nzval=Vector{ComplexF64}(undef,colptr[end]-1)
    @sync for worker in 1:workers
        Threads.@spawn begin
            arena=arenas[worker]
            for block in worker:workers:blocks
                count=blocknnz[block]
                count==0 && continue
                dest=colptr[bounds[block]]
                copyto!(rowval,dest,arena.rows,blockstart[block],count)
                copyto!(nzval,dest,arena.vals,blockstart[block],count)
            end
        end
    end
    SparseMatrixCSC(length(target),length(source),colptr,rowval,nzval)
end""", "R9 parallel")

io.open(PATH, "w", encoding="utf-8", newline="").write(text)
print("ALL OK")
