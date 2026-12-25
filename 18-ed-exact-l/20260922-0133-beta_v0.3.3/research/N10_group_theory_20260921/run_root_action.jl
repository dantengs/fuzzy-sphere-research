# Real N10 factor-action validation/microbenchmark; never constructs H or a kernel.
include(joinpath(@__DIR__,"basis_probe.jl"))
include(joinpath(@__DIR__,"factor_root_action.jl"))
using .FactorRootActions, LinearAlgebra, Serialization, TOML, Random, Statistics
const Local=N10BasisProbe.Local
const D=N10BasisProbe.D

function stage(label,started)
    println("STAGE ",label," unix=",time()," elapsed=",time()-started);flush(stdout)
end
function save_report(path,data)
    mkpath(dirname(path));open(path*".tmp","w") do io;TOML.print(io,data);end
    mv(path*".tmp",path;force=true)
end

"""Check raw one-cluster images against the specified physical target kernel.
Cache recomputation alone is only integrity; the discarded-image norm and one/
two-raising norm check that the target spin range has not removed channels.
This does not independently establish global edge JW/recoupling coefficients.
"""
function verify_local_factor(key,A,tower,coeff,layouts)
    ko,ki,power,ka,kb=key
    layout(k)=get!(() -> Local.local_layout(tower,k...),layouts,k)
    input=layout(ki);output=layout(ko)
    raw=zeros(output.dim,input.dim)
    for i in input.states,o in output.states
        R=D._cluster_bilinear(tower,o,i,ka,kb,tower.N-1)
        R===nothing && continue
        ri=output.offsets[D.cluster_key(o)]+1;ci=input.offsets[D.cluster_key(i)]+1
        @views raw[ri:ri+size(R,1)-1,ci:ci+size(R,2)-1].+=R
    end
    qi=coeff.Q[ki];qo=power==2 ? coeff.Q_upto1[ko] : coeff.Q[ko]
    image=raw*qi;projected=qo'*image
    integrity=norm(projected-A);scale=max(1.0,norm(image))
    leak=norm(image-qo*projected)
    na,nb,J=ko;middle=layout((na+1,nb-1,J))
    raised=Local.local_root(tower,output,middle)*image
    if power==2
        last=layout((na+2,nb-2,J))
        raised=Local.local_root(tower,middle,last)*raised
    end
    raising=norm(raised)
    integrity/scale<=2e-11 || error("saved factor integrity failed: $key")
    leak/scale<=2e-10 || error("physical target leakage: $key $leak")
    raising/scale<=2e-9 || error("physical target raising constraint: $key $raising")
    (integrity=integrity,leakage=leak,raising=raising,scale=scale)
end

function benchmark!(y,F,x,repetitions)
    mul!(y,F,x);mul!(y,F,x)
    allocated=@allocated mul!(y,F,x)
    samples=[@elapsed mul!(y,F,x) for _ in 1:repetitions]
    Dict("warm_seconds_median"=>median(samples),"warm_seconds_min"=>minimum(samples),
         "warm_seconds_samples"=>samples,"warm_allocated_bytes"=>allocated,"repetitions"=>repetitions)
end

function run_case(factordir,out,rep,L,tower,coeff,verified,layouts;repetitions=5)
    began=time();name="$(rep)_L$(L)";stage(name*" load_start",began)
    payload=deserialize(joinpath(factordir,"root_factors_$(name).jls"))
    payload.N==10 || error("N10 benchmark only")
    facts=RootFactors(payload);F=FactorRootAction(facts);Ft=adjoint(F)
    load_seconds=time()-began;stage(name*" local_range_start",began)
    t=time();checks=NamedTuple[];fresh=0
    for (key,A) in payload.cache
        if !haskey(verified,key)
            verified[key]=(check=verify_local_factor(key,A,tower,coeff,layouts),fingerprint=hash(A));fresh+=1
        end
        hash(A)==verified[key].fingerprint || error("inconsistent shared local factor across sectors: $key")
        push!(checks,verified[key].check)
    end
    range_seconds=time()-t
    # Distinct input/output group blocks are Frobenius-orthogonal. Never use this
    # edge sum if several terms share one block: interference would be missing.
    pairs=Set((e.source,e.target) for e in facts.edges)
    length(pairs)==length(facts.edges) || error("trace edge sum needs unique group blocks")
    trace=sum(e.coefficient^2*sum(abs2,e.A)*sum(abs2,e.B) for e in facts.edges)
    theory_trace=rep==:singlet ? (908626,2651386,4360150)[L+1] : 0
    trace_relative=rep==:singlet ? abs(trace-theory_trace)/theory_trace : 0.0
    rep==:singlet && trace_relative>2e-11 && error("independent SO5 branching trace mismatch: $trace != $theory_trace")
    stage(name*" random_adjoint_start",began);t=time()
    rng=MersenneTwister(20260921+L+(rep==:vector ? 100 : 0))
    x=randn(rng,size(F,2));y=randn(rng,size(F,1));normalize!(x);normalize!(y)
    Fx=zeros(size(F,1));Fty=zeros(size(F,2));errors=Float64[]
    for trial in 1:3
        trial>1 && (randn!(rng,x);normalize!(x);randn!(rng,y);normalize!(y))
        mul!(Fx,F,x);mul!(Fty,Ft,y)
        discrepancy=abs(dot(y,Fx)-dot(Fty,x))/max(1.0,norm(Fx)*norm(y),norm(Fty)*norm(x))
        push!(errors,discrepancy);discrepancy<2e-12 || error("adjoint identity failed")
    end
    # Owner scheduling test is implementation consistency, not independent physics.
    serial=FactorRootAction(facts;parallel=false);z=similar(Fx);mul!(z,serial,x)
    scheduling_error=norm(z-Fx);scheduling_error<2e-12*max(1.0,norm(Fx)) || error("owner scheduling mismatch")
    zold=copy(z);mul!(z,F,x,0.7,-0.3)
    axpby_error=norm(z-(0.7Fx-0.3zold));axpby_error<2e-12*max(1.0,norm(Fx)) || error("alpha/beta mismatch")
    validation_seconds=time()-t
    stage(name*" warm_benchmark_start",began)
    forward=benchmark!(Fx,F,x,repetitions);backward=benchmark!(Fty,Ft,y,repetitions)
    report=Dict("status"=>"PASS_RAW_GROUP_FACTOR_ACTION_ONLY","N"=>10,"L"=>L,"representation"=>string(rep),
        "scope"=>"Complete untrimmed constraint action; no C/X projection, SO5 kernel, final basis, H or spectrum constructed",
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "load_and_workspace_seconds"=>load_seconds,"local_range_validation_seconds"=>range_seconds,
        "action_validation_seconds"=>validation_seconds,"elapsed_seconds"=>time()-began,
        "maxrss_process_bytes"=>Sys.maxrss(),"memory_note"=>"maxrss is process-lifetime peak; payload and summarysize are not RSS",
        "forward_metrics"=>action_metrics(F),"adjoint_metrics"=>action_metrics(Ft),
        "forward_benchmark"=>forward,"adjoint_benchmark"=>backward,
        "random_adjoint_relative_errors"=>errors,"owner_serial_parallel_difference"=>scheduling_error,
        "alpha_beta_difference"=>axpby_error,"trace_FadjF"=>trace,"duplicate_group_blocks"=>0,
        "independent_branching_trace_checked"=>rep==:singlet,"independent_branching_trace"=>theory_trace,
        "independent_branching_trace_relative_error"=>trace_relative,
        "trace_theory_provenance"=>"local_branching.json exact Kostant multiplicities: sum m(k,k)*k(k+3)/2. Uses production C2 quadratic-form normalization and equality of four short-root component norms on SO4 scalars. Vector trace has no theory comparison here.",
        "local_factors_checked"=>length(checks),"local_factors_fresh_checked"=>fresh,
        "max_local_cache_integrity_norm"=>maximum(c.integrity for c in checks),
        "max_local_target_leakage_norm"=>maximum(c.leakage for c in checks),
        "max_local_target_leakage_relative"=>maximum(c.leakage/c.scale for c in checks),
        "max_local_raising_norm"=>maximum(c.raising for c in checks),
        "max_local_raising_relative"=>maximum(c.raising/c.scale for c in checks),
        "local_range_threshold_relative"=>2e-10,"local_raising_threshold_relative"=>2e-9,
        "global_edge_coefficient_independent_validation"=>"Trace comparison with independent branching is recorded separately when available; adjoint alone is not a physical normalization check")
    save_report(joinpath(out,"root_action_$(name).toml"),report)
    stage(name*" complete",began);report
end

function main(factordir,coeffdir,out)
    BLAS.set_num_threads(parse(Int,get(ENV,"ROOT_ACTION_BLAS_THREADS","1")))
    began=time();mkpath(out);stage("coefficients_load",began)
    coeff=deserialize(joinpath(coeffdir,"coefficients.jls"));tower=deserialize(joinpath(coeffdir,"tower.jls"))
    verified=Dict{Any,Any}();layouts=Dict{NTuple{3,Int},Any}();reports=Dict{String,Any}()
    repetitions=parse(Int,get(ENV,"ROOT_ACTION_REPETITIONS","5"));repetitions>=1 || error("positive repetitions required")
    for (rep,L) in ((:singlet,0),(:singlet,1),(:singlet,2),(:vector,0))
        reports["$(rep)_L$(L)"]=run_case(factordir,out,rep,L,tower,coeff,verified,layouts;repetitions)
        save_report(joinpath(out,"root_action_summary.toml"),Dict("cases"=>reports,"elapsed_seconds"=>time()-began,
            "scope"=>"raw-group constraint action only; no final kernel or Hamiltonian"))
        GC.gc()
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==3 || error("Usage: run_root_action.jl FACTOR_DIRECTORY COEFFICIENT_DIRECTORY OUTPUT_DIRECTORY")
    main(ARGS...)
end
