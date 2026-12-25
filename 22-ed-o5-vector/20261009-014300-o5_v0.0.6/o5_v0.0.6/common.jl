include(joinpath(@__DIR__,"..","o5_v0.0.2","run_so3lver.jl"))
include(joinpath(@__DIR__,"..","o5_v0.0.4","basis_pruned.jl"))
include(joinpath(@__DIR__,"..","o5_v0.0.4","threaded_action.jl"))
include(joinpath(@__DIR__,"observables_222.jl"))
include(joinpath(@__DIR__,"cached_rectangular.jl"))
using .O5PrunedBasis,.O5ThreadedAction,.O5Observables222,.O5CachedRectangular,Serialization,Sockets

function cpu_seconds()
    if Sys.iswindows()
        h=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
        a=Ref{UInt64}(0);b=Ref{UInt64}(0);k=Ref{UInt64}(0);u=Ref{UInt64}(0)
        ok=ccall((:GetProcessTimes,"kernel32"),Int32,(Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),h,a,b,k,u)
        ok!=0 || error("GetProcessTimes failed")
        return (k[]+u[])/1e7
    else
        ts=Ref{NTuple{2,Int64}}((0,0))
        ccall(:clock_gettime,Cint,(Cint,Ref{NTuple{2,Int64}}),2,ts)==0 || error("process CPU clock failed")
        return ts[][1]+ts[][2]/1e9
    end
end
plain(x::NamedTuple)=Dict(string(k)=>plain(v) for (k,v) in pairs(x))
plain(x::AbstractDict)=Dict(string(k)=>plain(v) for (k,v) in pairs(x))
plain(x::AbstractVector)=plain.(x)
plain(x)=x
file_sha(path)=open(io->bytes2hex(sha256(io)),path)
function save_state(path,value)
    isfile(path) && error("refusing to overwrite state artifact: $path")
    mkpath(dirname(path));serialize(path*".tmp",value);mv(path*".tmp",path)
    file_sha(path)
end
function settings(config)
    cfg=TOML.parsefile(config)
    point=TOML.parsefile(joinpath(@__DIR__,"..","o5_v0.0.4","couplings.toml"))
    point["U1"]==.197 && point["h1"]==-.0985 || error("coupling identity differs")
    point["audit_sha256"]==file_sha(joinpath(@__DIR__,"..","o5_v0.0.4","coupling_audit.json")) || error("coupling audit changed")
    FuzzifiED.ElementType=Float64;FuzzifiED.NumThreads=cfg["native_threads"]
    FuzzifiED.SilentStd=true;FuzzifiED.ObsMomIncr=true;BLAS.set_num_threads(1)
    cfg,point
end
function record(cfg,phase,point)
    Dict{String,Any}("version"=>"o5_v0.0.6","phase"=>phase,"status"=>"running","config"=>cfg,"coupling"=>point,
        "host"=>gethostname(),"julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "julia_version"=>string(VERSION),"fuzzified_version"=>string(pkgversion(FuzzifiED)),
        "stages"=>Dict{String,Any}(),"process_cpu_start_seconds"=>cpu_seconds(),"baseline_memory"=>memory(),
        "source_sha256"=>Dict(f=>file_sha(joinpath(@__DIR__,f)) for f in
            ("common.jl","worker.jl","ope_worker.jl","observables_222.jl","cached_rectangular.jl",
             "../o5_v0.0.4/basis_pruned.jl","../o5_v0.0.4/threaded_action.jl","../o5_v0.0.2/model_222.jl",
             "../o5_v0.0.2/runtime/vendor/KrylovKit/src/eigsolve/blocklanczos.jl")))
end
function stage6(f,r,key,path)
    r["active_stage"]=key;save_atomic(path,r);println("BEGIN ",key);flush(stdout)
    c=cpu_seconds();t=@timed f();cpu=cpu_seconds()-c
    r["stages"][key]=merge(memory(),Dict("seconds"=>t.time,"cpu_seconds"=>cpu,"average_busy_cores"=>cpu/max(t.time,eps()),
        "allocated_bytes"=>t.bytes,"gc_seconds"=>t.gctime))
    println("END ",key," wall=",t.time," cpu=",cpu);flush(stdout)
    r["active_stage"]="between_stages";save_atomic(path,r);t.value
end
function finish!(r,path,start)
    r["wall_seconds_after_imports"]=(time_ns()-start)/1e9
    r["cpu_seconds_after_imports"]=cpu_seconds()-r["process_cpu_start_seconds"]
    r["average_busy_cores"]=r["cpu_seconds_after_imports"]/r["wall_seconds_after_imports"]
    r["final_memory"]=memory();save_atomic(path,r)
end
function make_action(space,cpd;workers,native_threads)
    ident=(space.sgsp[1]===space.sgsp[2]) ? [1,1,2] : [1,2,3]
    sgop=BuildSegOperators(space.sgsp,cpd;ident_seg=ident,num_th=native_threads,disp_std=false)
    op,stats=build_cached_rectangular(space,cpd,sgop;num_th=1)
    prepared=prepare_action(op)
    action=workers==1 ? prepared : thread_action(prepared;workers)
    rng=MersenneTwister(20261006)
    x=normalize(randn(rng,space.dim))
    reference=*(op,x;num_th=native_threads)
    err=norm(action*x-reference)/max(1,norm(reference))
    err<1e-10 || error("prepared action differs from original CompOperator")
    stats["prepared_reference_relative_error"]=err
    return action,stats
end
function energy_clusters(es;tol=1e-8)
    groups=UnitRange{Int}[];i=1
    while i<=length(es)
        j=i
        while j<length(es) && abs(es[j+1]-es[i])<=tol;j+=1;end
        push!(groups,i:j);i=j+1
    end
    groups
end
