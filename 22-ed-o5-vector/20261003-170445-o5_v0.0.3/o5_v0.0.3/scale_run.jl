# Scaling harness only: all Hamiltonian/basis/action code is frozen v0.0.2.
include(joinpath(@__DIR__,"..","o5_v0.0.2","run_so3lver.jl"))

function scale_main(args)
    length(args)>=3 || error("usage: scale_run.jl output.toml Norb spectrum|operator|basis")
    output=args[1];n=parse(Int,args[2]);mode=args[3]
    6<=n<=10 || error("scaling scope is 6<=n<=10")
    mode in ("spectrum","operator","basis") || error("invalid scaling mode")
    FuzzifiED.ElementType=Float64;FuzzifiED.NumThreads=1;FuzzifiED.SilentStd=true
    FuzzifiED.ObsMomIncr=true;BLAS.set_num_threads(1)
    r=Dict{String,Any}("version"=>"o5_v0.0.3","kernel_version"=>"o5_v0.0.2",
        "Norb"=>n,"Ne"=>n,"L"=>0,"q1"=>0,"q2"=>0,"Pv_mod2"=>0,
        "U1"=>0.197,"h1"=>-0.0985,"mode"=>mode,"status"=>"running",
        "scope"=>"exact L,Cartan,parity; not full SO5 irrep",
        "num_th"=>1,"blas_threads"=>BLAS.get_num_threads(),"julia_threads"=>Threads.nthreads(),
        "stages"=>Dict{String,Any}(),"baseline_memory"=>memory(),
        "source_sha256"=>Dict("scale_run.jl"=>bytes2hex(sha256(read(@__FILE__))),
            ("../o5_v0.0.2/"*f=>bytes2hex(sha256(read(joinpath(@__DIR__,"..","o5_v0.0.2",f))))
              for f in ("model_222.jl","basis_222.jl","prepared_action.jl",
                        "runtime/vendor/FuzzifiED/src/so3lver/core/comp_operator.jl",
                        "runtime/vendor/KrylovKit/src/eigsolve/blocklanczos.jl"))...))
    start=time_ns()
    function checkpoint()
        r["elapsed_seconds_after_imports"]=(time_ns()-start)/1e9
        r["latest_memory"]=memory();save_atomic(output,r)
    end
    function measure(f,label)
        r["active_stage"]=label;checkpoint()
        println("BEGIN ",label);flush(stdout)
        timed=@timed f()
        r["stages"][label]=merge(memory(),Dict("seconds"=>timed.time,"allocated_bytes"=>timed.bytes,"gc_seconds"=>timed.gctime))
        println("END ",label," seconds=",timed.time);flush(stdout)
        r["active_stage"]="between_stages";checkpoint()
        timed.value
    end
    try
        model=measure("model") do;build_model(n);end
        segments=measure("segment_basis") do;build_segments(n;num_th=1);end
        r["segment_max_parent_dims"]=[maximum(b.dim for b in s.bs) for s in segments.spaces]
        r["segment_reduced_dims"]=[s.ptr_st[end][end]-1 for s in segments.spaces]
        space=measure("composite_basis") do;build_space(segments,0);end
        r["dimension"]=space.dim;r["composite_channels"]=space.nch
        expected=TOML.parsefile(joinpath(@__DIR__,"counts.toml"))
        r["parent_M0_dimension"]=expected["n$(n)_M0"]
        space.dim==expected["n$(n)_L0"] || error("dimension differs from integer character count")
        if mode=="basis"
            r["status"]="complete";return
        end
        sgop=measure("segment_operators") do
            BuildSegOperators(segments.spaces,model.hamiltonian;ident_seg=segments.ident_seg,num_th=1,disp_std=false)
        end
        op=measure("composite_operator") do;BuildCompOperator(space,model.hamiltonian,sgop;num_th=1);end
        action=measure("prepare_action") do;prepare_action(op);end
        r["operator_memory"]=action_stats(action;original=op)
        Random.seed!(20261003)
        x=normalize(randn(space.dim));y=normalize(randn(space.dim))
        diagnostics=measure("action_validation") do
            a=action*x;original=op*x
            err=norm(a-original)/max(1,norm(original))
            herm=abs(dot(y,a)-dot(action*y,x))
            err<1e-11 && herm<1e-10 || error("action validation failed")
            Dict("reference_relative_error"=>err,"hermiticity_error"=>herm)
        end
        r["action_validation"]=diagnostics
        r["matvec_seconds"]=(@elapsed for _ in 1:10;action*x;end)/10
        scratch=similar(x);mul!(scratch,action,x)
        r["inplace_matvec_allocated_bytes"]=@allocated mul!(scratch,action,x)
        checkpoint()
        if mode=="spectrum"
            r["solver_runs"]=Dict{String,Any}()
            previous=nothing
            for (p,ncv,seed) in ((16,96,20261003),(24,144,20261004))
                key="block$(p)_ncv$(ncv)"
                energies,vectors=measure("solve_"*key) do
                    Random.seed!(seed)
                    initial=KrylovKit.Block([randn(space.dim) for _ in 1:p])
                    alg=KrylovKit.BlockLanczos(tol=1e-10,krylovdim=ncv,maxiter=600,verbosity=0)
                    solve=@timed KrylovKit.eigsolve(action,initial,12,:SR,alg)
                    values,vecs,info=solve.value
                    info.converged>=12 || error("fewer than12 converged eigenpairs")
                    vs=hcat(vecs...)
                    residuals=[norm(action*vs[:,i]-values[i]*vs[:,i]) for i in eachindex(values)]
                    orth=norm(vs'*vs-I)
                    maximum(residuals)<1e-8 && orth<1e-8 || error("eigenpair verification failed")
                    # Direct frozen-kernel check on each of the lowest12 states.
                    frozen_res=[norm(op*vs[:,i]-values[i]*vs[:,i]) for i in 1:12]
                    maximum(frozen_res)<1e-8 || error("frozen-kernel eigen residual failed")
                    r["solver_runs"][key]=Dict("blocksize"=>p,"ncv"=>ncv,"seed"=>seed,
                        "numops"=>info.numops,"converged"=>info.converged,"energies"=>values,
                        "solver_seconds"=>solve.time,"solver_allocated_bytes"=>solve.bytes,
                        "residuals"=>residuals,"frozen_residuals_first12"=>frozen_res,"orthogonality_error"=>orth)
                    values,vs
                end
                if previous!==nothing
                    delta=maximum(abs.(previous[1][1:12].-energies[1:12]))
                    delta<1e-8 || error("lowest12 spectrum changes with blocksize/ncv/seed")
                    r["lowest12_stability_error"]=delta
                    # Compare invariant spans only at a complete energy-cluster boundary.
                    k=12
                    while k>1 && abs(energies[k]-energies[k-1])<1e-7;k-=1;end
                    k-=1
                    if k>0
                        sv=svdvals(previous[2][:,1:k]'*vectors[:,1:k])
                        r["complete_cluster_span_states"]=k
                        r["complete_cluster_span_min_singular_value"]=minimum(sv)
                        1-minimum(sv)<1e-7 || error("low energy subspaces disagree")
                    end
                    r["multiplicity_evidence"]="stable under two block sizes, Krylov dimensions and seeds; not independent completeness proof"
                end
                previous=(energies,vectors);checkpoint()
            end
        end
        r["status"]="complete"
    catch exception
        r["status"]="failed";r["error"]=sprint(showerror,exception);rethrow()
    finally
        checkpoint()
    end
end
scale_main(ARGS)
