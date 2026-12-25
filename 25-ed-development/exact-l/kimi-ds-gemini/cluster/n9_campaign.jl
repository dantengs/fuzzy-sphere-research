# Independent scheduler-owned campaigns. Launch with the ordinary cluster environment.
using LinearAlgebra, Random, TOML, Serialization, Dates, Statistics, FuzzySphereCore, SO5DQCP

const PROGRAM_START=time_ns()
struct Timespec
    seconds::Int64
    nanoseconds::Int64
end
function process_cpu_checked()
    if Sys.islinux()
        t=Ref(Timespec(0,0))
        ccall(:clock_gettime,Cint,(Cint,Ref{Timespec}),2,t)==0 || error("process CPU clock failed")
        return t[].seconds+t[].nanoseconds*1e-9
    elseif Sys.iswindows()
        creation=Ref{UInt64}(0); exit=Ref{UInt64}(0); kernel=Ref{UInt64}(0); user=Ref{UInt64}(0)
        handle=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
        ok=ccall((:GetProcessTimes,"kernel32"),Int32,
          (Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),handle,creation,exit,kernel,user)
        ok!=0 || error("process CPU clock failed")
        return Float64(kernel[]+user[])*1e-7
    end
    error("process CPU timing supports Linux and Windows")
end
process_cpu()=try process_cpu_checked() catch; NaN end
const PROGRAM_CPU=process_cpu()
wall_since(t)=(time_ns()-t)*1e-9
function timed(f)
    w=time_ns(); c=process_cpu(); value=f()
    value,Dict("wall_seconds"=>wall_since(w),"process_cpu_seconds"=>process_cpu()-c)
end
function save_toml(path,data)
    tmp=path*".tmp"
    open(io->TOML.print(io,data),tmp,"w")
    mv(tmp,path;force=true)
end
function memory_metric_payload(metric)
    Dict{String,Any}("value"=>(metric.available ? metric.value : "unavailable"),
      "unit"=>metric.unit,"source"=>metric.source,"kind"=>string(metric.kind),
      "available"=>metric.available)
end
function memory_snapshot()
    measurements=memory_measurements()
    Dict{String,Any}("current_rss"=>memory_metric_payload(measurements.current_rss),
      "peak_rss"=>memory_metric_payload(measurements.peak_rss),
      "julia_heap"=>memory_metric_payload(measurements.julia_heap))
end
function options(args)
    o=Dict("N"=>"9","mode"=>"inner","workers"=>"1","repetitions"=>"3",
      "allocated-cores"=>string(Threads.nthreads()),"output"=>"results/n9_campaign")
    iseven(length(args)) || error("arguments are --key value pairs")
    for i in 1:2:length(args)
        startswith(args[i],"--") || error("expected --key")
        key=args[i][3:end]; haskey(o,key) || error("unknown option $key")
        o[key]=args[i+1]
    end
    N=parse(Int,o["N"]); workers=parse(Int,o["workers"])
    reps=parse(Int,o["repetitions"]); cores=parse(Int,o["allocated-cores"])
    o["mode"] in ("inner","outer","batch_inner") || error("mode is inner, batch_inner or outer")
    reps>=3 || error("at least three repetitions are required")
    1<=workers<=Threads.nthreads() || error("workers must fit Julia threads")
    cores>=1 || error("allocated cores must be positive")
    o["mode"]!="outer" && workers!=1 && error("inner and batch_inner require workers=1")
    (;N,workers,reps,cores,mode=o["mode"],output=abspath(o["output"]))
end
function reference_energies(N)
    N==9 && return [12.48294773182338,14.903393854580436,17.220290692214462]
    N==6 && return [7.661140392733609,10.63308781587431,13.5330508530038]
    N==4 && return [4.480491492451541,8.065163648896519,11.712451553489418]
    nothing
end
function solve_one(s,U,V0,rep,job,cfg)
    label="task_r$(lpad(rep,2,'0'))_j$(lpad(job,2,'0'))"
    path=joinpath(cfg.output,label)
    started=time_ns()
    try
        setup=time_ns()
        H=hamiltonian(s,V0;compact=true,isometry=U,parallel=cfg.mode!="outer" && Threads.nthreads()>1)
        setup_seconds=wall_since(setup)
        started_solve=time_ns()
        state=lowest_states(H;nev=3,tol=1e-8,atol=1e-7,method=:iterative,
          maxspace=96,maxiter=500,rng=MersenneTwister(42))
        solve_seconds=wall_since(started_solve)
        # Preserve usable explicit arrays first, before comparison or optional telemetry.
        payload=(N=cfg.N,V0=V0,two_L=0,q1=0,q2=0,discrete_sector="C+ W+++",
          E=state.E,V=state.V,relative_residuals=state.residuals,
          absolute_residuals=state.info.absolute_residuals)
        open(io->serialize(io,payload),path*".jls.tmp","w")
        mv(path*".jls.tmp",path*".jls";force=true)
        gold=V0 == -0.915 ? reference_energies(cfg.N) : nothing
        difference=gold===nothing ? nothing : maximum(abs,state.E-gold)
        valid=all(isfinite,state.E) && maximum(state.residuals)<=1e-8 &&
          maximum(state.info.absolute_residuals)<=1e-7 && (difference===nothing || difference<=1e-7)
        result=Dict{String,Any}("N"=>cfg.N,"V0"=>V0,"repetition"=>rep,"job"=>job,
          "energies"=>state.E,"relative_residuals"=>state.residuals,
          "absolute_residuals"=>state.info.absolute_residuals,"valid"=>valid,
          "action_setup_wall_seconds"=>setup_seconds,"solve_wall_seconds"=>solve_seconds,
          "matvecs"=>state.info.matvecs,"iterations"=>state.info.iterations,
          "multiplicity_evidence"=>string(state.info.multiplicity_evidence),
          "array_file"=>label*".jls","mode"=>cfg.mode,"workers"=>cfg.workers,
          "julia_threads"=>Threads.nthreads(),"task_wall_seconds"=>wall_since(started))
        difference===nothing || (result["reference_max_energy_difference"]=difference)
        save_toml(path*".toml",result)
        result
    catch err
        # Prior .jls remains usable if a later comparison/reporting operation fails.
        result=Dict{String,Any}("N"=>cfg.N,"V0"=>V0,"repetition"=>rep,"job"=>job,
          "valid"=>false,"error"=>sprint(showerror,err),"task_wall_seconds"=>wall_since(started))
        save_toml(path*".toml",result)
        result
    end
end
function run_batch(s,U,values,rep,cfg)
    results=Vector{Dict{String,Any}}(undef,length(values))
    if cfg.workers==1
        for j in eachindex(values); results[j]=solve_one(s,U,values[j],rep,j,cfg); end
    else
        jobs=Channel{Int}(length(values))
        for j in eachindex(values); put!(jobs,j); end
        close(jobs)
        @sync for _ in 1:cfg.workers
            Threads.@spawn for j in jobs
                results[j]=solve_one(s,U,values[j],rep,j,cfg)
            end
        end
    end
    results
end
function main(args)
    cfg=options(args); mkpath(cfg.output); BLAS.set_num_threads(1)
    phases=Dict{String,Any}()
    _,phases["warmup"]=timed() do
        s4=build_sector(4); U4=compact_isometry(s4)
        H4=hamiltonian(s4,-0.915;compact=true,isometry=U4,parallel=cfg.mode!="outer" && Threads.nthreads()>1)
        lowest_states(H4;nev=3,tol=1e-8,atol=1e-7,method=:iterative,maxspace=96,rng=MersenneTwister(42))
        warmcfg=merge(cfg,(N=4,output=joinpath(cfg.output,"warmup")))
        mkpath(warmcfg.output)
        warmed=run_batch(s4,U4,fill(-0.915,cfg.workers),0,warmcfg)
        all(r->r["valid"],warmed) || error("N4 harness warmup failed; inspect saved warmup results")
    end
    println((stage="build",N=cfg.N,mode=cfg.mode,threads=Threads.nthreads(),workers=cfg.workers)); flush(stdout)
    s,phases["build"]=timed(() -> build_sector(cfg.N))
    U,phases["isometry"]=timed(() -> compact_isometry(s))
    probe=hamiltonian(s,-0.915;compact=true,isometry=U,parallel=cfg.mode!="outer" && Threads.nthreads()>1)
    x=randn(MersenneTwister(42),size(probe,1)); x/=norm(x); y=similar(x)
    _,phases["action_warmup"]=timed(() -> mul!(y,probe,x))
    action_trials=Dict{String,Any}[]
    for i in 1:7
        _,m=timed(() -> mul!(y,probe,x)); push!(action_trials,Dict{String,Any}(m))
    end
    action_bytes=@allocated mul!(y,probe,x)
    probe=nothing; x=nothing; y=nothing; GC.gc()
    values=cfg.mode=="inner" ? [-0.915] : [-1.02,-0.99,-0.96,-0.945,-0.915,-0.90,-0.87,-0.84]
    batches=Dict{String,Any}[]
    for rep in 1:cfg.reps
        println((stage="solve",repetition=rep,jobs=length(values))); flush(stdout)
        results,m=timed(() -> run_batch(s,U,values,rep,cfg))
        valid=count(r->r["valid"],results)
        batch=Dict{String,Any}("repetition"=>rep,"wall_seconds"=>m["wall_seconds"],
          "process_cpu_seconds"=>m["process_cpu_seconds"],"completed_valid"=>valid,
          "requested"=>length(values),"throughput_valid_per_second"=>valid/m["wall_seconds"],
          "allocated_core_seconds"=>cfg.cores*m["wall_seconds"],
          "cpu_utilization_fraction"=>m["process_cpu_seconds"]/(cfg.cores*m["wall_seconds"]))
        batch_memory=memory_snapshot()
        batch["memory_after_batch"]=batch_memory
        # Keep the prior summary key for consumers; it now carries the same
        # OS high-water RSS source in bytes, or an explicit unavailable marker.
        batch["cumulative_process_peak_rss_bytes"]=batch_memory["peak_rss"]["value"]
        push!(batches,batch)
        save_toml(joinpath(cfg.output,"batch_r$(lpad(rep,2,'0')).toml"),batch)
    end
    summary=Dict{String,Any}("N"=>cfg.N,"Ne"=>2cfg.N,"two_L"=>0,"q1"=>0,"q2"=>0,
      "discrete_sector"=>"C+ W+++","full_dimension"=>s.dim,"compact_dimension"=>U.compact_dimension,
      "mode"=>cfg.mode,"workers"=>cfg.workers,"repetitions"=>cfg.reps,"V0_workload"=>values,
      "julia_threads"=>Threads.nthreads(),"blas_threads"=>1,"allocated_cores"=>cfg.cores,
      "nev"=>3,"tol"=>1e-8,"atol"=>1e-7,"maxspace"=>96,"seed_per_job"=>42,
      "phases"=>phases,"action_trials"=>action_trials,"action_allocated_bytes"=>action_bytes,
      "batches"=>batches,"total_completed_valid"=>sum(b["completed_valid"] for b in batches),
      "total_requested"=>sum(b["requested"] for b in batches),
      "median_batch_wall_seconds"=>median([b["wall_seconds"] for b in batches]),
      "median_batch_cpu_seconds"=>median([b["process_cpu_seconds"] for b in batches]),
      "median_batch_cpu_utilization_fraction"=>median([b["cpu_utilization_fraction"] for b in batches]),
      "median_action_wall_seconds"=>median([a["wall_seconds"] for a in action_trials]),
      "post_load_total_wall_seconds"=>wall_since(PROGRAM_START),
      "post_load_total_process_cpu_seconds"=>process_cpu()-PROGRAM_CPU,"created"=>string(now()),
      "julia_version"=>string(VERSION),
      "memory_final"=>memory_snapshot(),
      "timing_semantics"=>"Process CPU counted once per phase/batch, never summed across concurrent tasks. Task times are wall only. Batch includes setup, solves and result I/O. Program total starts before warmup. Memory snapshots report current RSS, OS peak RSS high-water, and Julia live heap with separate source/kind/unit/availability fields; peak is cumulative at sample time, not isolated phase allocation.",
      "spectral_scope"=>"Three converged compact-sector states; baseline agreement at V0=-0.915, no full-spectrum completeness claim.")
    summary["cumulative_process_peak_rss_bytes"]=summary["memory_final"]["peak_rss"]["value"]
    save_toml(joinpath(cfg.output,"summary.toml"),summary)
    all(b->b["completed_valid"]==b["requested"],batches) || error("Some solves failed; saved task results identify them")
    println((stage="done",summary=joinpath(cfg.output,"summary.toml")))
end
main(ARGS)
