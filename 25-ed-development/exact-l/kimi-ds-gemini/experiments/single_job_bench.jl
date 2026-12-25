# Same script can run against the frozen pre-optimization project or this project.
using FuzzySphereCore, LinearAlgebra, SparseArrays, Serialization, TOML, Random
import O5Vector, SO5DQCP

struct BenchClock
    seconds::Int64
    nanoseconds::Int64
end
function bench_cpu()
    t=Ref(BenchClock(0,0))
    ccall(:clock_gettime,Cint,(Cint,Ref{BenchClock}),2,t)==0 || error("CPU clock")
    t[].seconds+1e-9*t[].nanoseconds
end
function bench_timed(f)
    t=time_ns(); c=bench_cpu(); measured=@timed f()
    measured.value,Dict{String,Any}("wall_seconds"=>(time_ns()-t)*1e-9,
        "cpu_seconds"=>bench_cpu()-c,"gc_seconds"=>measured.gctime,
        "allocated_bytes"=>measured.bytes)
end
bench_median(v)=sort(v)[cld(length(v),2)]
function bench_memory_metric(metric)
    Dict{String,Any}(
        "value"=>(metric.available ? metric.value : "unavailable"),
        "unit"=>metric.unit,
        "source"=>metric.source,
        "kind"=>string(metric.kind),
        "available"=>metric.available)
end
function bench_memory_snapshot()
    if !isdefined(FuzzySphereCore,:memory_measurements)
        unavailable=kind->Dict{String,Any}("value"=>"unavailable","unit"=>"bytes",
            "source"=>"FuzzySphereCore.memory_measurements unavailable",
            "kind"=>kind,"available"=>false)
        return Dict{String,Any}("current_rss"=>unavailable("current_rss"),
            "peak_rss"=>unavailable("peak_rss"),"julia_heap"=>unavailable("julia_live_heap"))
    end
    metrics=getfield(FuzzySphereCore,:memory_measurements)()
    Dict{String,Any}(
        "current_rss"=>bench_memory_metric(metrics.current_rss),
        "peak_rss"=>bench_memory_metric(metrics.peak_rss),
        "julia_heap"=>bench_memory_metric(metrics.julia_heap))
end
function bench_numa_pages()
    counts=Dict{String,Int}()
    try
        for line in eachline("/proc/self/numa_maps"), m in eachmatch(r"\bN(\d+)=(\d+)",line)
            node="N"*m.captures[1]
            counts[node]=get(counts,node,0)+parse(Int,m.captures[2])
        end
    catch
        # Optional page-placement telemetry must not discard a solved spectrum.
    end
    counts
end
function bench_save(out,data)
    open(io->TOML.print(io,data;sorted=true),joinpath(out,"summary.toml"),"w")
end

function bench_prepare(model,N,path)
    mkpath(dirname(path))
    if model=="dqcp"
        s=SO5DQCP.build_sector(N)
        U=SO5DQCP.compact_isometry(s)
        H=SO5DQCP.hamiltonian(s,-.915;compact=true,isometry=U,parallel=false)
        x=randn(MersenneTwister(314),size(H,1)); y=H*x
        serialize(path,(;space=s,U,x,y))
    else
        ctx=O5Vector.ExactLContext(N)
        for n in 0:N; O5Vector.NativeO5.hw(ctx.orbit,n); end
        serialize(path,ctx)
    end
end

function bench_solve(H,nev,ortho)
    kw=(;nev,tol=1e-8,atol=1e-7,method=:iterative,maxiter=1200,
         maxspace=max(96,8nev+32),rng=MersenneTwister(42))
    isdefined(FuzzySphereCore,:apply!) ? lowest_states(H;kw...,orthogonalization=ortho) :
        lowest_states(H;kw...)
end

function bench_run(model,N,path,out,label,sector,ortho)
    mkpath(out); start=time_ns()
    memory_at_start=bench_memory_snapshot()
    BLAS.set_num_threads(parse(Int,get(ENV,"BENCH_BLAS","1")))
    parallel=Threads.nthreads()>1
    nev=parse(Int,get(ENV,"BENCH_NEV","3"))
    reps=parse(Int,get(ENV,"BENCH_REPEATS","3"))
    # Warm compilation on a small actual Hamiltonian. Target-size model data and
    # buffers are subsequently fresh, shared by this ONE eigensolve at a time.
    if model=="dqcp"
        w=SO5DQCP.build_sector(4); wu=SO5DQCP.compact_isometry(w)
        wh=SO5DQCP.hamiltonian(w,-.915;compact=true,isometry=wu,parallel)
    else
        w=O5Vector.prepare_exact_l(4)
        wh=at(AffineFamily([RowSparseAction(A;parallel) for A in w.family.terms],w.family.coefficients),
            (U1=.197,h1=-.0985))
    end
    bench_solve(wh,min(3,size(wh,1)-1),ortho)
    memory_after_warmup=bench_memory_snapshot()
    stored,loadtime=bench_timed(()->deserialize(path))
    preparation=Dict{String,Float64}()
    if model=="dqcp"
        H,preparation=bench_timed(()->SO5DQCP.hamiltonian(stored.space,-.915;
            compact=true,isometry=stored.U,parallel))
        x=stored.x; reference=stored.y
    else
        L=sector=="stress" ? 2 : sector=="descendant" ? 1 : 0
        p,preparation=bench_timed(()->O5Vector.prepare_exact_l(N;L,context=stored))
        H=at(AffineFamily([RowSparseAction(A;parallel) for A in p.family.terms],p.family.coefficients),
            (U1=.197,h1=-.0985))
        x=randn(MersenneTwister(314),size(H,1))
        reference=sum(a*(A*x) for (a,A) in zip([1.,-.197,-.0985],p.family.terms))
    end
    y=zeros(length(x)); mul!(y,H,x)
    probe_error=norm(y-reference)/max(norm(reference),1.)
    probe_error<1e-11 || error("parallel action disagrees with serial coefficients")
    serialize(joinpath(out,"probe.jls"),(;x,y))
    action=Float64[]
    for _ in 1:9
        t=time_ns();mul!(y,H,x);push!(action,(time_ns()-t)*1e-9)
    end
    X=randn(MersenneTwister(315),size(H,1),12)
    apply(H,X)
    block=Float64[]
    for _ in 1:3
        t=time_ns();apply(H,X);push!(block,(time_ns()-t)*1e-9)
    end
    memory_after_preparation=bench_memory_snapshot()
    results=Dict{String,Any}[]
    summary=Dict{String,Any}("model"=>model,"N"=>N,"label"=>label,"sector"=>sector,
        "threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "orthogonalization"=>string(ortho),"nev"=>nev,"dimension"=>size(H,1),
        "requested_repetitions"=>reps,"numa_pages_after_preparation"=>bench_numa_pages(),
        "gc_threads"=>get(ENV,"BENCH_GC_THREADS","1"),
        "memory_policy"=>get(ENV,"BENCH_MEMORY_POLICY","default"),
        "memory_at_start"=>memory_at_start,
        "memory_after_warmup"=>memory_after_warmup,
        "memory_after_preparation"=>memory_after_preparation,
        "load"=>loadtime,"preparation"=>preparation,"action_probe_error"=>probe_error,
        "action_median_seconds"=>bench_median(action),"block12_median_seconds"=>bench_median(block),
        "action_storage_bytes"=>Base.summarysize(H),"runs"=>results,
        "scope"=>"One parameter point, one eigensolve at a time; identical dataset and physical model. Preparation differs by model: O5 includes fresh native assembly, DQCP cached-sector setup only. Full process metrics include load/warmup; no cross-model or cached-vs-uncached speedup claims.")
    bench_save(out,summary)
    for rep in 1:reps
        memory_before_solve=bench_memory_snapshot()
        state,metrics=bench_timed(()->bench_solve(H,nev,ortho))
        metrics["memory_before_solve"]=memory_before_solve
        metrics["memory_after_solve"]=bench_memory_snapshot()
        serialize(joinpath(out,"states_$rep.jls"),(;E=state.E,V=state.V,
            residuals=state.residuals,absolute_residuals=state.info.absolute_residuals))
        metrics["energies"]=state.E
        metrics["max_absolute_residual"]=maximum(state.info.absolute_residuals)
        metrics["iterations"]=state.info.iterations
        metrics["matvecs"]=state.info.matvecs
        if hasproperty(state.info,:phase_seconds)
            metrics["phase_seconds"]=Dict(string(k)=>v for (k,v) in pairs(state.info.phase_seconds))
        end
        push!(results,metrics)
        summary["solve_median_seconds"]=bench_median([r["wall_seconds"] for r in results])
        summary["completed_solves"]=rep
        summary["script_wall_seconds"]=(time_ns()-start)*1e-9
        summary["numa_pages_after_solve"]=bench_numa_pages()
        bench_save(out,summary)
        println((model,N,label,rep,seconds=metrics["wall_seconds"],energies=state.E));flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    mode,model=ARGS[1:2];N=parse(Int,ARGS[3]);data=ARGS[4]
    if mode=="prepare"
        BLAS.set_num_threads(1);bench_prepare(model,N,data)
    else
        bench_run(model,N,data,ARGS[5],ARGS[6],length(ARGS)>6 ? ARGS[7] : "scalar",
            Symbol(length(ARGS)>7 ? ARGS[8] : "mgs"))
    end
end
