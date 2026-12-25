# Bounded solver-only probe. Reads alpha N10 coordinates; writes no physical spectra.
using LinearAlgebra, Random, Serialization, TOML, Dates, SHA, Sockets
const SOURCE = ARGS[1]
const INPUT = ARGS[2]
const OUTPUT = ARGS[3]
pushfirst!(LOAD_PATH, joinpath(SOURCE,"models"))
pushfirst!(LOAD_PATH, joinpath(SOURCE,"packages"))
using FuzzySphereCore, SO5DQCP, Arpack
BLAS.set_num_threads(1)
const LIMIT = 90.0
const NEV = 8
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
    open(joinpath(OUTPUT,"n10_measurement.toml"),"w") do io
        TOML.print(io,data;sorted=true)
    end
end
function runprobe(H,solver)
    GC.gc()
    A=MeteredAction(H)
    before=procstats()
    started=time(); A.deadline=started+LIMIT
    status="unknown"; extra=Dict{String,Any}()
    try
        if solver=="block_ritz"
            s=lowest_states(A;nev=NEV,method=:iterative,tol=1e-8,atol=1e-7,
                maxiter=1200,maxspace=MAXSPACE,orthogonalization=:mgs,rng=MersenneTwister(42))
            status="solver_returned"
            extra["iterations"]=s.info.iterations
            extra["returned_states"]=length(s.E)
            extra["maximum_absolute_residual"]=maximum(s.info.absolute_residuals)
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
        end
    catch e
        status=e isa ProbeDeadline ? "deadline_truncated" : "error"
        extra["error"]=sprint(showerror,e)
    end
    elapsed=time()-started
    after=procstats()
    cpu_seconds=after["process_cpu_seconds"]-before["process_cpu_seconds"]
    merge(Dict{String,Any}("solver"=>solver,"status"=>status,"elapsed_seconds"=>elapsed,
        "requested_nev"=>NEV,"capacity"=>MAXSPACE,"soft_limit_seconds"=>LIMIT,
        "operator_calls"=>A.calls,"operator_vectors"=>A.vectors,"action_seconds"=>A.action_seconds,
        "non_action_seconds"=>max(0,elapsed-A.action_seconds),"before"=>before,"after"=>after,
        "process_cpu_seconds"=>cpu_seconds,"mean_cores"=>cpu_seconds/elapsed,
        "allocation_cpu_utilization"=>cpu_seconds/(elapsed*Threads.nthreads()),
        "physical_acceptance"=>false),extra)
end
function main()
    mkpath(OUTPUT)
    data=Dict{String,Any}("N"=>10,"sector"=>"scalar","theta"=>-0.9437,
        "source"=>SOURCE,"input"=>INPUT,"hostname"=>gethostname(),
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "started_at"=>string(now()),"scope"=>"alpha exact-L scalar solver-only; no eigenvalue acceptance",
        "limits"=>"90 s deadline checked before operator calls; a block call or orthogonalization may overrun",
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
    for solver in ("block_ritz","arpack")
        println((stage="solver_start",solver));flush(stdout)
        data[solver]=runprobe(H,solver)
        report!(data)
        println(data[solver]);flush(stdout)
    end
    data["completed_at"]=string(now());report!(data)
end
main()
