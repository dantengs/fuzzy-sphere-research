# Bounded solver-only probe. Reads alpha N10 coordinates; writes no physical spectra.
using LinearAlgebra, Random, Serialization, TOML, Dates, SHA, Sockets
const SOURCE = ARGS[1]
const INPUT = ARGS[2]
const OUTPUT = ARGS[3]
pushfirst!(LOAD_PATH, joinpath(SOURCE,"models"))
pushfirst!(LOAD_PATH, joinpath(SOURCE,"packages"))
using FuzzySphereCore, SO5DQCP, Arpack
BLAS.set_num_threads(1)
const LIMIT = 600.0
const NEV = 12
const MAXSPACE = 160
const CLOCK_TICKS = parse(Float64,strip(read(`getconf CLK_TCK`,String)))

struct ProbeDeadline <: Exception end
mutable struct MeteredAction{T,H} <: AbstractMatrix{T}
    H::H
    deadline::Float64
    calls::Int
    vectors::Int
    action_seconds::Float64
end
MeteredAction(H;deadline=Inf)=MeteredAction{eltype(H),typeof(H)}(H,deadline,0,0,0.0)
Base.size(H::MeteredAction)=size(H.H)
Base.size(H::MeteredAction,d::Integer)=size(H.H,d)
LinearAlgebra.issymmetric(::MeteredAction)=true
LinearAlgebra.ishermitian(::MeteredAction)=true
function LinearAlgebra.mul!(y::AbstractVector,A::MeteredAction,x::AbstractVector)
    time()>A.deadline && throw(ProbeDeadline())
    t=time_ns(); mul!(y,A.H,x)
    A.action_seconds+=(time_ns()-t)*1e-9; A.calls+=1; A.vectors+=1
    y
end
function FuzzySphereCore.apply!(Y::AbstractMatrix,A::MeteredAction,X::AbstractMatrix)
    time()>A.deadline && throw(ProbeDeadline())
    t=time_ns(); FuzzySphereCore.apply!(Y,A.H,X)
    A.action_seconds+=(time_ns()-t)*1e-9; A.calls+=1; A.vectors+=size(X,2)
    Y
end
function procstats()
    d=Dict{String,Any}()
    fields=split(split(read("/proc/self/stat",String),") ";limit=2)[2])
    d["process_cpu_seconds"]=(parse(Float64,fields[12])+parse(Float64,fields[13]))/CLOCK_TICKS
    for ln in eachline("/proc/self/status")
        if startswith(ln,"VmRSS:") || startswith(ln,"VmHWM:")
            parts=split(ln);d[replace(parts[1],":"=>"")*"_KiB"]=parse(Int,parts[2])
        end
    end
    d
end
function report!(data)
    open(joinpath(OUTPUT,"n10_complete_measurement.toml"),"w") do io
        TOML.print(io,data;sorted=true)
    end
end
function runprobe(H,solver;limit=LIMIT)
    GC.gc()
    A=MeteredAction(H)
    before=procstats()
    started=time(); A.deadline=started+limit
    status="unknown"; extra=Dict{String,Any}()
    values=Float64[];vectors=zeros(size(H,1),0)
    try
        if solver=="block_ritz"
            s=lowest_states(A;nev=NEV,method=:iterative,tol=1e-8,atol=1e-7,
                maxiter=1200,maxspace=MAXSPACE,orthogonalization=:mgs,rng=MersenneTwister(42))
            status="solver_returned"
            extra["iterations"]=s.info.iterations
            extra["returned_states"]=length(s.E)
            extra["maximum_absolute_residual"]=maximum(s.info.absolute_residuals)
            extra["absolute_residual_gate_pass"]=maximum(s.info.absolute_residuals)<=1e-7
            values=s.E;vectors=s.V
        else
            vals,vecs,nconv,niter,nmult,resid=Arpack.eigs(A;nev=NEV,ncv=MAXSPACE,
                which=:SR,tol=1e-8,maxiter=1200,v0=randn(MersenneTwister(42),size(H,1)),check=2)
            status=nconv>=NEV ? "solver_returned" : "partial_return"
            extra["iterations"]=niter;extra["nconv"]=nconv;extra["nmult"]=nmult
            extra["returned_states"]=length(vals)
            residuals=Float64[]
            work=zeros(size(H,1))
            for j in eachindex(vals)
                mul!(work,A,view(vecs,:,j))
                push!(residuals,norm(work-vals[j]*view(vecs,:,j)))
            end
            extra["maximum_absolute_residual"]=maximum(residuals;init=0.0)
            extra["absolute_residual_gate_pass"]=!isempty(residuals) && maximum(residuals)<=1e-7
            order=sortperm(real.(vals));values=real.(vals[order]);vectors=real.(vecs[:,order])
        end
    catch e
        status=e isa ProbeDeadline ? "deadline_truncated" : "error"
        extra["error"]=sprint(showerror,e)
    end
    elapsed=time()-started
    after=procstats()
    cpu_seconds=after["process_cpu_seconds"]-before["process_cpu_seconds"]
    stats=merge(Dict{String,Any}("solver"=>solver,"status"=>status,"elapsed_seconds"=>elapsed,
        "requested_nev"=>NEV,"capacity"=>MAXSPACE,"soft_limit_seconds"=>limit,
        "operator_calls"=>A.calls,"operator_vectors"=>A.vectors,"action_seconds"=>A.action_seconds,
        "non_action_seconds"=>max(0,elapsed-A.action_seconds),"before"=>before,"after"=>after,
        "process_cpu_seconds"=>cpu_seconds,"mean_cores"=>cpu_seconds/elapsed,
        "allocation_cpu_utilization"=>cpu_seconds/(elapsed*Threads.nthreads()),
        "physical_acceptance"=>false),extra)
    if status=="solver_returned"
        t=time();absres=Float64[];relres=Float64[];work=zeros(size(H,1))
        for j in eachindex(values)
            mul!(work,H,view(vectors,:,j))
            scale=max(norm(work),abs(values[j]),1)
            r=norm(work-values[j]*view(vectors,:,j))
            push!(absres,r);push!(relres,r/scale)
        end
        stats["independent_validation_seconds"]=time()-t
        stats["independent_max_absolute_residual"]=maximum(absres)
        stats["independent_max_relative_residual"]=maximum(relres)
        stats["independent_gate_pass"]=maximum(absres)<=1e-7 && maximum(relres)<=1e-8
        stats["orthogonality_defect"]=opnorm(vectors'*vectors-I)
    end
    (stats=stats,E=values,V=vectors)
end
function comparison(a,b)
    (length(a.E)==NEV && length(b.E)==NEV) || return Dict("status"=>"one_or_both_not_returned")
    delta=maximum(abs.(a.E-b.E))
    sigma=svdvals(a.V'*b.V)
    boundary=min(last(a.E),last(b.E))-1e-7
    ia=findall(<(boundary),a.E);ib=findall(<(boundary),b.E)
    interior=length(ia)==length(ib) && !isempty(ia) ? minimum(svdvals(a.V[:,ia]'*b.V[:,ib])) : 0.0
    Dict("status"=>"compared","maximum_eigenvalue_difference"=>delta,
        "full_subspace_min_singular_value"=>minimum(sigma),
        "interior_dimension_a"=>length(ia),"interior_dimension_b"=>length(ib),
        "interior_subspace_min_singular_value"=>interior,
        "matched_eigenvalues"=>delta<=1e-7,
        "full_subspace_match"=>minimum(sigma)>=1-1e-5,
        "both_independent_residual_gates"=>a.stats["independent_gate_pass"] && b.stats["independent_gate_pass"],
        "block_over_arpack_wall_ratio"=>b.stats["elapsed_seconds"]/a.stats["elapsed_seconds"],
        "physical_acceptance"=>false)
end
function main()
    mkpath(OUTPUT)
    data=Dict{String,Any}("N"=>10,"sector"=>"scalar","theta"=>-0.9437,
        "source"=>SOURCE,"input"=>INPUT,"hostname"=>gethostname(),
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "started_at"=>string(now()),"scope"=>"alpha exact-L scalar solver-only; no eigenvalue acceptance",
        "limits"=>"600 s deadline checked before operator calls; a block call or orthogonalization may overrun",
        "solver_compilation"=>"toy operator warmup; concrete N10 solver specialization compilation may remain")
    for rel in ("models/SO5DQCP/src/action.jl","packages/FuzzySphereCore/src/solvers.jl")
        data["sha256_"*basename(rel)]=bytes2hex(sha256(read(joinpath(SOURCE,rel))))
    end
    report!(data)
    # Compile common eigensolver paths before restoring the expensive operator.
    toy=Diagonal(collect(1.0:200.0))
    try lowest_states(MeteredAction(toy);nev=2,method=:iterative,maxiter=1,maxspace=20) catch end
    Arpack.eigs(MeteredAction(toy);nev=2,ncv=20,which=:SR,tol=1e-6,maxiter=100,check=2)
    println((stage="prepare_start",at=string(now())));flush(stdout)
    t=time()
    seed=deserialize(joinpath(INPUT,"basis.jls"))
    c=deserialize(joinpath(INPUT,"scalar_coordinates.jls"))
    s=SO5DQCP.build_sector(10;two_L=c.two_L,q1=c.q1,q2=c.q2,tower=seed)
    s.dim==c.dim || error("saved dimension mismatch")
    length(s.channels)==length(c.channels) || error("saved channel count mismatch")
    # Compare the full serialized coordinate ordering, beyond just dimension.
    io1=IOBuffer();serialize(io1,s.channels)
    io2=IOBuffer();serialize(io2,c.channels)
    take!(io1)==take!(io2) || error("saved channel ordering mismatch")
    family=SO5DQCP.affine_family(s;compact=true,isometry=c.U,parallel=true)
    H=at(family,-0.9437)
    data["preparation_seconds"]=time()-t;data["dimension"]=size(H,1)
    data["coordinate_order_verified"]=true
    x=randn(MersenneTwister(17),size(H,1));y=similar(x)
    t=time();mul!(y,H,x);data["operator_warmup_seconds"]=time()-t
    data["warmup_norm"]=norm(y);data["prepared_memory"]=procstats()
    report!(data)
    println((stage="prepare_done",seconds=data["preparation_seconds"],dimension=size(H,1)));flush(stdout)
    # Compile each concrete operator/solver path without accepting a result.
    for solver in ("arpack","block_ritz")
        println((stage="concrete_solver_warmup",solver));flush(stdout)
        warm=runprobe(H,solver;limit=2.0)
        data["warmup_"*solver]=warm.stats;report!(data)
    end
    allresults=Dict{String,Any}();total_deadline=time()+35*60
    for (trial,order) in enumerate((("arpack","block_ritz"),("block_ritz","arpack")))
        for solver in order
            remaining=total_deadline-time()
            remaining>60 || break
            key="trial"*string(trial)*"_"*solver
            println((stage="solver_start",trial,solver));flush(stdout)
            result=runprobe(H,solver;limit=min(LIMIT,remaining))
            allresults[key]=result;data[key]=result.stats
            report!(data);println(result.stats);flush(stdout)
        end
        ka="trial"*string(trial)*"_arpack";kb="trial"*string(trial)*"_block_ritz"
        if haskey(allresults,ka) && haskey(allresults,kb)
            data["trial"*string(trial)*"_comparison"]=comparison(allresults[ka],allresults[kb])
            report!(data);println(data["trial"*string(trial)*"_comparison"]);flush(stdout)
        end
    end
    data["completed_at"]=string(now());report!(data)
end
main()

