#!/usr/bin/env julia
# Fresh process per case. Full input vectors and numerical contract are identical.
using LinearAlgebra,Serialization,SHA,TOML,Random
length(ARGS)==7||error("run_case.jl CODE PROFILE OUTPUT NATIVE a b MODE(kernel|full)")
const CODE=abspath(ARGS[1]);const CANDIDATE=isfile(joinpath(CODE,"..","..","migration","CheckpointImport.jl"))
module Producer end
Base.include(Producer,joinpath(CODE,"extend_targets.jl"))
# The immutable reference has an unconditional duplicate common include. Remove
# only that include when co-loading both literal runners in this isolated module.
kk=read(joinpath(CODE,"run_kk.jl"),String)
if !CANDIDATE
    kk=replace(kk,r"(?m)^include\(joinpath\(@__DIR__,\s*\"common.jl\"\)\)\s*$"=>"# already loaded by extend_targets.jl";count=1)
end
Base.include_string(Producer,kk,joinpath(CODE,"run_kk.jl"))
struct TimedOperator{T}
    inner::T
    calls::Vector{Float64}
end
function Base.:*(op::TimedOperator,x::AbstractVector;kwargs...)
    t=time_ns();y=*(op.inner,x;kwargs...);push!(op.calls,(time_ns()-t)/1e9);y
end
hashfile(p)=open(io->bytes2hex(sha256(io)),p)
function timed(f)
    t=time_ns();result=@timed f();(result.value,(time_ns()-t)/1e9,result.gctime,result.bytes)
end
function stage(p,s)
    if CANDIDATE;Producer.threads(p,s)
    elseif s in (:orthog,:projection);Producer.threads(p,:action);BLAS.set_num_threads(1)
    else;Producer.threads(p,s);end
end
function save(path,x)
    Producer.save_checkpoint(path,x)
end
function main()
    profile=abspath(ARGS[2]);out=abspath(ARGS[3]);native=parse(Int,ARGS[4]);a=parse(Int,ARGS[5]);b=parse(Int,ARGS[6]);mode=ARGS[7]
    mode in ("kernel","full")||error("Wrong mode");ispath(out)&&error("Refusing existing benchmark case");mkpath(out)
    p=Producer.load_profile(profile);p["action_threads"]=native;p["output_root"]=joinpath(out,"phase_metrics")
    # Baseline uses its actual BLAS=1 action/orthogonalization policy. Candidate
    # uses explicit profile action/projection/orthog pools; they are recorded.
    native<=Threads.nthreads()||error("Insufficient Julia pool")
    pair,build_pair_wall,_,_=timed(()->Producer.assemble_pair(p,a,b))
    ops,build_block_wall,_,_=timed(()->Producer.block_ops(p,pair,2))
    S,source_load_wall,_,_=timed(()->CANDIDATE ? Producer.frozen_window(p,a,b,2;context=pair) : Producer.frozen_window(p,a,b,2))
    T,target_load_wall,_,_=timed(()->CANDIDATE ? Producer.frozen_window(p,a,b,1;context=pair) : Producer.frozen_window(p,a,b,1))
    ns=length(S.E);probes=unique([1,cld(ns,2),ns]);probe_col=Dict(j=>i for (i,j) in enumerate(probes))
    function build_kk()
        CANDIDATE&&return Producer.kk_operators(pair,2,1)
        stage(p,:build);ss=Producer.BuildCompSpace(pair.sp,[2p["N"],0,0],4);ts=Producer.BuildCompSpace(pair.sp,[2p["N"],0,0],2)
        c=Producer.generator_candidates(p["N"]);terms=[c.density_squared,c.symplectic_pair_squared]
        [Producer.BuildCompOperator(ss,ts,t,Producer.BuildSegOperators(pair.sp,t),2;disp_std=false) for t in terms]
    end
    kkops,build_kk_wall,_,_=timed(build_kk)
    stage(p,:action);ops.H*S.V[:,1];ops.C*S.V[:,1];for op in kkops;op*S.V[:,1];end
    GC.gc();records=Any[];reference=nothing
    for repetition in 1:3
        Hp=zeros(ns,ns);Cp=zeros(ns,ns);Ms=[zeros(length(T.E),ns) for _ in 1:2];G=zeros(2,2,ns)
        hi=zeros(S.dim,length(probes));ci=similar(hi);ki=[zeros(T.dim,length(probes)) for _ in 1:2]
        action_s=0.;projection_s=0.;start=time_ns()
        for j in 1:ns
            stage(p,:action);t=time_ns();x=S.V[:,j];h=ops.H*x;c=ops.C*x;images=[op*x for op in kkops];action_s+=(time_ns()-t)/1e9
            stage(p,:projection);t=time_ns();mul!(view(Hp,:,j),S.V',h);mul!(view(Cp,:,j),S.V',c)
            for q in 1:2
                mul!(view(Ms[q],:,j),T.V',images[q])
                for r in 1:2;G[q,r,j]=dot(images[q],images[r]);end
            end
            projection_s+=(time_ns()-t)/1e9
            if haskey(probe_col,j)
                k=probe_col[j];hi[:,k]=h;ci[:,k]=c;for q in 1:2;ki[q][:,k]=images[q];end
            end
        end
        result=(H_projected=Hp,C2_projected=Cp,overlaps=Ms,image_gram=G,probe_indices=probes,full_H_images=hi,full_C2_images=ci,full_KK_images=ki)
        norm(Hp-Diagonal(S.E))<=1e-6*max(1,sqrt(ns))||error("Frozen H action mismatch")
        norm(Cp-Diagonal(S.C2))<=1e-6*max(1,sqrt(ns))||error("Frozen C2 action mismatch")
        if reference!==nothing
            for f in (:H_projected,:C2_projected,:image_gram,:full_H_images,:full_C2_images)
                A=getproperty(reference,f);B=getproperty(result,f);norm(A-B)<=1e-9*max(1,norm(A))||error("Repeated action drift $f")
            end
            for q in 1:2
                norm(reference.overlaps[q]-Ms[q])<=1e-9*max(1,norm(Ms[q]))||error("Repeated KK projection drift")
                norm(reference.full_KK_images[q]-ki[q])<=1e-9*max(1,norm(ki[q]))||error("Repeated full KK image drift")
            end
        end
        reference=result
        push!(records,Dict("repetition"=>repetition,"kernel_wall_s"=>(time_ns()-start)/1e9,"action_s"=>action_s,"projection_s"=>projection_s,"source_columns"=>ns,"H_C_KK_action_count"=>4ns))
        GC.gc()
    end
    policy=CANDIDATE ? Producer.execution_policy(p) : (build_native=p["build_native"],build_blas=p["build_blas"],action_threads=native,action_blas=1,projection_blas=1,orthog_blas=1,julia_threads=Threads.nthreads(),context_cache_gib=0.)
    common=(N=p["N"],g=p["g"],a=a,b=b,source_l=2,target_l=1,source_sha=S.sha,target_sha=T.sha,basis_sha=p["basis_sha256"],source_run_sha=p["source_run_sha256"],source_E=S.E,source_C2=S.C2,target_E=T.E,target_C2=T.C2,
        producer_code_sha=Producer.code_sha(),producer_profile_sha=hashfile(profile),package_sha=Producer.PACKAGE_SHA,execution_policy=policy,mode=mode,solver_seed=71231+100a+10b+2,solver_requested=48)
    save(joinpath(out,"measurements.ckpt"),merge(common,reference))
    report=Dict{String,Any}("schema"=>"n11-matched-performance-case-v1","status"=>"passed_kernel_physics","candidate"=>CANDIDATE,"N"=>p["N"],"g"=>p["g"],"a"=>a,"b"=>b,"mode"=>mode,"native_threads"=>native,"julia_threads"=>Threads.nthreads(),"code_sha"=>Producer.code_sha(),"profile_sha"=>hashfile(profile),"source_sha"=>S.sha,"target_sha"=>T.sha,"source_run_sha"=>p["source_run_sha256"],"basis_sha"=>p["basis_sha256"],"execution_policy"=>Dict(string(k)=>v for (k,v) in pairs(policy)),"kernel_repetitions"=>records,"source_dim"=>S.dim,"target_dim"=>T.dim,"source_count"=>ns,"build_pair_wall_s"=>build_pair_wall,"build_block_wall_s"=>build_block_wall,"build_kk_wall_s"=>build_kk_wall,"source_load_wall_s"=>source_load_wall,"target_load_wall_s"=>target_load_wall,"source_vectors_probe_indices"=>probes)
    if CANDIDATE
        report["semantic_identity"]=Dict(string(k)=>v for (k,v) in pairs(Producer.semantic_identity(p)))
        report["semantic_sha256"]=Producer.semantic_digest(p)
    end
    if mode=="full"
        seed=common.solver_seed;k=48;H=TimedOperator(ops.H,Float64[]);C=TimedOperator(ops.C,Float64[]);stage(p,:orthog)
        solve=()->CANDIDATE ? Producer.solve_window(H,C,S.dim,k,seed;policy=p) : Producer.solve_window(H,C,S.dim,k,seed)
        solution,wall,gc,bytes=timed(solve);n=length(solution.E);length(H.calls)>=n||error("Cannot separate diagnostics from callbacks")
        callback_calls=H.calls[1:end-n];callback_s=sum(callback_calls)
        save(joinpath(out,"solver.ckpt"),merge(solution,common))
        report["status"]="passed_kernel_and_solver_physics";report["solver_wall_s"]=wall;report["solver_gc_s"]=gc;report["solver_allocated_bytes"]=bytes
        report["solver_callback_count"]=length(callback_calls);report["solver_callback_wall_s"]=callback_s;report["solver_H_diagnostic_wall_s"]=sum(H.calls[end-n+1:end]);report["solver_C2_total_wall_s"]=sum(C.calls)
        report["solver_other_wall_s"]=max(0,wall-sum(H.calls)-sum(C.calls));report["solver_other_interpretation"]="orthogonalization/reorthogonalization, eigendecomposition, allocations and orchestration; excludes measured H/C2 actions"
        report["solver_converged"]=solution.converged;report["solver_returned"]=n;report["solver_max_H_residual"]=maximum(solution.d.rh);report["solver_max_C2_residual"]=maximum(solution.d.rc);report["solver_orthogonality"]=solution.d.orthogonality
    end
    report["harness_sha"]=hashfile(@__FILE__)
    open(joinpath(out,"measurement.toml"),"w") do io;TOML.print(io,report;sorted=true);end
    println("BENCH_CASE_PASS ",out)
end
main()
