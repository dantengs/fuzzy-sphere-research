include(joinpath(@__DIR__,"..","o5_v0.0.2","run_so3lver.jl"))
include(joinpath(@__DIR__,"basis_pruned.jl"))
include(joinpath(@__DIR__,"composite_cached.jl"))
include(joinpath(@__DIR__,"threaded_action.jl"))
using .O5PrunedBasis,.O5CachedComposite,.O5ThreadedAction,Serialization

plain(x::NamedTuple)=Dict(string(k)=>plain(v) for (k,v) in pairs(x))
plain(x::AbstractDict)=Dict(string(k)=>plain(v) for (k,v) in pairs(x))
plain(x::AbstractVector)=plain.(x)
plain(x)=x

function run_real(args)
    output=args[1];n=parse(Int,args[2]);mode=args[3]
    n in (6,8,10) || error("validated scope n=6,8,10")
    mode in ("basis","operator","spectrum") || error("unknown mode")
    point=TOML.parsefile(joinpath(@__DIR__,"couplings.toml"))
    point["history_grid_tuned"] && point["U1"]==.197 && point["h1"]==-.0985 || error("coupling identity differs")
    bytes2hex(sha256(read(joinpath(@__DIR__,"coupling_audit.json"))))==point["audit_sha256"] || error("audit hash differs")
    FuzzifiED.ElementType=Float64;FuzzifiED.NumThreads=8;FuzzifiED.SilentStd=true
    FuzzifiED.ObsMomIncr=true;BLAS.set_num_threads(1)
    r=Dict{String,Any}("version"=>"o5_v0.0.4","Norb"=>n,"Ne"=>n,"L"=>0,"q1"=>0,"q2"=>0,"Pv_mod2"=>0,
        "mode"=>mode,"status"=>"running","coupling"=>point,"julia_threads"=>Threads.nthreads(),
        "native_threads"=>8,"blas_threads"=>1,"stages"=>Dict{String,Any}(),"baseline_memory"=>memory(),
        "scope"=>"complete L0,Cartan0,even internal parity block; full SO5 R not preblocked",
        "source_sha256"=>Dict(f=>bytes2hex(sha256(read(joinpath(@__DIR__,f)))) for f in
            ("scale_run.jl","basis_pruned.jl","composite_cached.jl","threaded_action.jl","couplings.toml",
             "../o5_v0.0.2/model_222.jl","../o5_v0.0.2/prepared_action.jl",
             "../o5_v0.0.2/runtime/vendor/KrylovKit/src/eigsolve/blocklanczos.jl")))
    start=time_ns()
    function checkpoint()
        r["elapsed_seconds_after_imports"]=(time_ns()-start)/1e9
        r["latest_memory"]=memory();save_atomic(output,r)
    end
    function measure(f,label)
        r["active_stage"]=label;checkpoint();println("BEGIN ",label);flush(stdout)
        t=@timed f()
        r["stages"][label]=merge(memory(),Dict("seconds"=>t.time,"allocated_bytes"=>t.bytes,"gc_seconds"=>t.gctime))
        r["active_stage"]="between_stages";checkpoint()
        println("END ",label," seconds=",t.time);flush(stdout)
        t.value
    end
    try
        model=measure("model") do;build_model(n;U1=point["U1"],h1=point["h1"]);end
        segments=measure("pruned_segment_basis") do;build_pruned_segments(n;num_th=8);end
        r["pruning"]=plain(segments.pruning)
        space=measure("composite_basis") do;build_pruned_space(segments);end
        r["dimension"]=space.dim;r["composite_channels"]=space.nch
        counts=TOML.parsefile(joinpath(@__DIR__,"..","o5_v0.0.3","counts.toml"))
        space.dim==counts["n$(n)_L0"] || error("integer dimension differs")
        if mode=="basis";r["status"]="complete";return;end
        sgop=measure("segment_operators") do
            BuildSegOperators(segments.spaces,model.hamiltonian;ident_seg=segments.ident_seg,num_th=8,disp_std=false)
        end
        op,cache_info=measure("cached_composite_operator") do
            build_cached_operator(space,model.hamiltonian,sgop;max_cache_entries=2_000_000)
        end
        r["recoupling_cache"]=cache_info
        if n<=8
            measure("independent_assembly_check") do
                reference=BuildCompOperator(space,model.hamiltonian,sgop;num_th=8)
                r["angular_matrices_bitwise_equal"]=all(
                    reinterpret(UInt64,vec(op.mat9j[d][e]))==reinterpret(UInt64,vec(reference.mat9j[d][e]))
                    for d in 1:op.nd for e in eachindex(op.mat9j[d]))
                r["angular_matrices_bitwise_equal"] || error("angular matrices differ at the bit level")
            end
        end
        model=nothing;sgop=nothing;GC.gc()
        prepared=measure("prepare_action") do;prepare_action(op);end
        threaded=measure("prepare_threaded_action") do;thread_action(prepared;workers=Threads.nthreads());end
        r["tensor_task_count"]=length(prepared.tasks)
        r["destination_groups"]=length(threaded.groups)
        Random.seed!(20261004);x=normalize(randn(space.dim));y=normalize(randn(space.dim))
        measure("frozen_action_check") do
            hx=threaded*x;old=*(op,x;num_th=8)
            err=norm(hx-old)/max(1,norm(old));r["frozen_action_relative_error"]=err
            r["hermiticity_error"]=abs(dot(y,hx)-dot(threaded*y,x))
            err<1e-11 && r["hermiticity_error"]<1e-10 || error("action validation failed")
        end
        timings=Dict{String,Any}();actions=Any[prepared]
        for w in (2,4,Threads.nthreads())
            push!(actions,ThreadedAction(prepared,threaded.groups,threaded.scratch[1:w]))
        end
        for (w,a) in zip((1,2,4,Threads.nthreads()),actions)
            a*x
            timings[string(w)]=(@elapsed for _ in 1:3;a*x;end)/3
        end
        selected=argmin([timings[string(w)] for w in (1,2,4,Threads.nthreads())])
        action=actions[selected]
        r["matvec_profile_seconds"]=timings;r["selected_workers"]=(1,2,4,Threads.nthreads())[selected]
        println("SELECTED_WORKERS ",r["selected_workers"]," MATVEC ",timings);flush(stdout)
        checkpoint()
        if mode=="operator";r["status"]="complete";return;end
        r["solver_runs"]=Dict{String,Any}();previous=nothing
        for (p,ncv,seed) in ((16,128,20261004),(24,192,20261005))
            key="p$(p)_ncv$(ncv)";calls=Ref(0);last_report=Ref(time_ns())
            function apply_h(v)
                z=action*v;calls[]+=1
                if time_ns()-last_report[]>20e9
                    r["progress"]=Dict("solver"=>key,"matvec_calls"=>calls[])
                    checkpoint();println("SOLVE_PROGRESS ",key," matvecs=",calls[]);flush(stdout)
                    last_report[]=time_ns()
                end
                z
            end
            values,vectors=measure("eigensolve_"*key) do
                Random.seed!(seed)
                initial=KrylovKit.Block([randn(space.dim) for _ in 1:p])
                alg=KrylovKit.BlockLanczos(tol=1e-10,krylovdim=min(space.dim,ncv),maxiter=600,verbosity=0)
                t=@timed KrylovKit.eigsolve(apply_h,initial,12,:SR,alg)
                es,vs,info=t.value
                r["solver_runs"][key]=Dict("blocksize"=>p,"ncv"=>min(space.dim,ncv),"seed"=>seed,
                    "converged"=>info.converged,"numops"=>info.numops,"solver_seconds"=>t.time,
                    "solver_allocated_bytes"=>t.bytes,"energies"=>es)
                info.converged>=12 || error("fewer than12 converged eigenpairs")
                es,hcat(vs...)
            end
            measure("eigenpair_validation_"*key) do
                residuals=[norm(prepared*vectors[:,i]-values[i]*vectors[:,i]) for i in eachindex(values)]
                orth=norm(vectors'*vectors-I)
                r["solver_runs"][key]["serial_H_residuals"]=residuals
                r["solver_runs"][key]["orthogonality_error"]=orth
                maximum(residuals)<1e-8 && orth<1e-8 || error("eigenpairs failed direct checks")
                if previous===nothing
                    frozen=norm(*(op,vectors[:,1];num_th=8)-values[1]*vectors[:,1])
                    r["frozen_ground_state_H_residual"]=frozen
                    frozen<1e-8 || error("ground state frozen-kernel residual failed")
                else
                    delta=maximum(abs.(previous[1][1:12].-values[1:12]))
                    r["lowest12_stability_error"]=delta
                    delta<1e-8 || error("lowest12 changes with solver configuration")
                    k=12
                    while k>1 && abs(values[k]-values[k-1])<1e-7;k-=1;end
                    k-=1
                    sv=svdvals(previous[2][:,1:k]'*vectors[:,1:k])
                    r["span_check_states"]=k;r["span_min_singular_value"]=minimum(sv)
                    1-minimum(sv)<1e-7 || error("low-energy subspaces differ")
                end
                if n==8
                    reference=TOML.parsefile(joinpath(@__DIR__,"..","o5_v0.0.3","results","n8_spectrum.toml"))
                    es=reference["solver_runs"]["block16_ncv96"]["energies"]
                    err=maximum(abs.(values[1:12].-es[1:12]));r["v3_lowest12_error"]=err
                    err<1e-8 || error("n8 baseline differs")
                end
            end
            if n==10
                artifact=joinpath(dirname(output),"n10_$(key)_states.jls")
                measure("save_states_"*key) do
                    serialize(artifact,(;version="o5_v0.0.4",coupling=point,space,energies=values,vectors))
                    r["solver_runs"][key]["state_artifact"]=abspath(artifact)
                    r["solver_runs"][key]["state_artifact_sha256"]=open(artifact) do io;bytes2hex(sha256(io));end
                end
            end
            previous=(values,vectors);checkpoint()
        end
        r["multiplicity_scope"]="two block/seed/ncv checks; no independent full-spectrum completeness proof"
        r["status"]="complete"
    catch exc
        r["status"]="failed";r["error"]=sprint(showerror,exc);rethrow()
    finally
        checkpoint()
    end
end
run_real(ARGS)
