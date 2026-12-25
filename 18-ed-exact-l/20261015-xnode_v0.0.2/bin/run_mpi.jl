# Run with the same Julia/MPI environment on every rank. No Tcc imports here.
using LinearAlgebra, KrylovKit, Serialization, TOML
include(joinpath(@__DIR__,"..","src","XNode.jl"))
using .XNode
Base.include(XNode,joinpath(@__DIR__,"..","src","mpi_transport.jl"))
import MPI
MPI.Init(threadlevel=:funneled)
try
    length(ARGS)==2 || error("usage: run_mpi.jl SHARD_DIRECTORY NEW_RESULT_DIRECTORY")
    transport=XNode.MPITransport()
    rank=transport_rank(transport); P=transport_size(transport)
    BLAS.set_num_threads(1)
    directory=abspath(ARGS[1]); output=abspath(ARGS[2])
    meta=TOML.parsefile(joinpath(directory,"manifest.toml"))
    meta["ranks"]==P || error("MPI rank count differs from prepared partition")
    cfg=meta["provenance"]
    budget=Int(cfg["rank_budget_bytes"]); reserve=Int(cfg["runtime_reserve_bytes"])
    if haskey(ENV,"SLURM_MEM_PER_NODE")
        node_mib=parse(Int,ENV["SLURM_MEM_PER_NODE"])
        node_mib==0 || 2big(budget)<=big(node_mib)*2^20 || error("two rank budgets exceed allocated node memory")
    elseif haskey(ENV,"SLURM_MEM_PER_CPU") && haskey(ENV,"SLURM_CPUS_PER_TASK")
        big(budget)<=big(parse(Int,ENV["SLURM_MEM_PER_CPU"]))*parse(Int,ENV["SLURM_CPUS_PER_TASK"])*2^20 || error("rank budget exceeds allocated task memory")
    end
    # All ranks compare the tiny manifest before any iterative communication.
    manifest_digest=collect(XNode.sha256(read(joinpath(directory,"manifest.toml"))))
    MPI.Allreduce(manifest_digest,MPI.MIN,transport.comm)==MPI.Allreduce(manifest_digest,MPI.MAX,transport.comm) || error("different manifests on ranks")
    if rank==0
        ispath(output) && error("result directory already exists; choose a new directory")
        mkpath(output)
    end
    MPI.Barrier(transport.comm)
    loaded=read_shard(directory,rank+1;max_file_bytes=budget-reserve)
    loaded.operator.workers<=Threads.nthreads() || error("Julia thread count below prepared worker count")
    counts=[local_length(l) for l in loaded.partition.layouts]
    ctx=DistContext(transport,counts;max_workspace_bytes=budget-reserve)
    action=DistributedAction(loaded.operator,loaded.partition,ctx;memory_budget_bytes=budget,
        vector_slots=meta["vector_slots"],overhead_bytes=reserve)
    # Seed by physical coordinate, independent of rank count/orientation. No full
    # seed vector is allocated. This provides identical global starts across plans.
    initial=zeros(eltype(loaded.operator),local_length(ctx))
    for tile in loaded.operator.layout.tiles
        z=tile.local_offset
        for j in tile.cols, i in tile.rows
            index=tile.off+(j-1)*tile.m2+i-1
            initial[z]=sin(Float64(index))+cos(0.731*index); z+=1
        end
    end
    x=DistVector(initial,ctx)
    nev=Int(cfg["nev"]); k=Int(cfg["krylovdim"])
    k=min(k,global_length(ctx))
    t0=time()
    vals,vecs,info=KrylovKit.eigsolve(action,x,nev,:SR;ishermitian=true,krylovdim=k,tol=1e-10,maxiter=200)
    info.converged>=nev || error("insufficient converged eigenpairs: $(info.converged)/$nev")
    residuals=[norm(action(vecs[i])-vals[i]*vecs[i]) for i in 1:nev]
    gram=[dot(vecs[i],vecs[j]) for i in 1:nev,j in 1:nev]
    all(isfinite,vals[1:nev]) && all(isfinite,residuals) || error("non-finite eigensolution")
    all(residuals .<= 1e-8 .* max.(1.0,abs.(vals[1:nev]))) || error("eigenpair residual gate failed")
    opnorm(gram-I,Inf)<1e-8 || error("orthogonality gate failed")
    # Vectors remain distributed in output; no gather-to-root checkpoint peak.
    serialize(joinpath(output,"vectors_rank_$(lpad(rank,4,'0')).jls"),
        (rank=rank,layout=loaded.operator.layout,values=vals[1:nev],vectors=[v.data for v in vecs[1:nev]]))
    MPI.Barrier(transport.comm)
    if rank==0
        summary=Dict("status"=>"validated_eigenpairs_full_space","completeness_certified"=>false,"ranks"=>P,"dimension"=>global_length(ctx),
            "eigenvalues"=>vals[1:nev],"residuals"=>residuals,"orthogonality_error"=>opnorm(gram-I,Inf),
            "seconds"=>time()-t0,"symmetry_reduced"=>false,"mpi_library"=>MPI.Get_library_version(),
            "shard_manifest_sha256"=>bytes2hex(manifest_digest))
        open(io->TOML.print(io,summary;sorted=true),joinpath(output,"summary.toml"),"w")
        println("XNODE_SOLVE_PASS ",summary)
    end
catch err
    showerror(stderr,err,catch_backtrace()); println(stderr)
    # A rank-local I/O/allocation error must not strand peers in a collective.
    MPI.Abort(MPI.COMM_WORLD,1)
finally
    MPI.Finalized() || MPI.Finalize()
end
