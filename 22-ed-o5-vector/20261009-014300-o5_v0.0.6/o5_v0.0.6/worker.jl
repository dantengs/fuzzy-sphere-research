include(joinpath(@__DIR__,"common.jl"))

function solve_worker(config,out)
    cfg,point=settings(config);r=record(cfg,"solve",point);start=time_ns();report=joinpath(out,"solve.toml")
    try
        n,L,q1,q2,p=cfg["n"],cfg["L"],cfg["q1"],cfg["q2"],cfg["p"]
        segments=stage6(r,"basis",report) do
            build_pruned_segments(n;L,q1,q2,parity=p,num_th=cfg["native_threads"])
        end
        space=build_pruned_space(segments)
        space.dim==cfg["expected_dimension"] || error("independent dimension count differs")
        r["dimension"]=space.dim;r["pruning"]=plain(segments.pruning)
        action=stage6(r,"Hamiltonian",report) do
            model=build_model(n;U1=point["U1"],h1=point["h1"])
            a,stats=make_action(space,model.hamiltonian;workers=cfg["workers"],native_threads=cfg["native_threads"])
            r["assembly"]=stats;a
        end
        GC.gc()
        Random.seed!(cfg["seed"])
        want=min(space.dim,cfg["requested_states"]+cfg["guard_states"])
        calls=Ref(0);tick=Ref(time_ns())
        function apply_h(x)
            y=action*x;calls[]+=1
            if time_ns()-tick[]>30e9
                r["matvec_calls"]=calls[];r["current_memory"]=memory();save_atomic(report,r)
                println("PROGRESS matvecs=",calls[]);flush(stdout);tick[]=time_ns()
            end
            y
        end
        es,V=stage6(r,"eigensolve",report) do
            if space.dim<=cfg["dense_limit"]
                matrix=hcat((action*x for x in eachcol(Matrix{Float64}(I,space.dim,space.dim)))...)
                norm(matrix-matrix')<1e-9 || error("dense H not Hermitian")
                f=eigen(Symmetric(matrix));f.values,f.vectors
            else
                b=min(cfg["blocksize"],space.dim)
                ncv=min(space.dim,max(cfg["ncv"],want+2b))
                init=KrylovKit.Block([randn(space.dim) for _ in 1:b])
                alg=KrylovKit.BlockLanczos(tol=cfg["tolerance"],krylovdim=ncv,maxiter=cfg["maxiter"],verbosity=0)
                values,vecs,info=KrylovKit.eigsolve(apply_h,init,want,:SR,alg)
                r["solver_converged"]=info.converged;r["solver_numops"]=info.numops
                info.converged>=want || error("eigensolver did not converge requested guard window")
                values,hcat(vecs...)
            end
        end
        order=sortperm(es);es=es[order];V=V[:,order]
        HV=stage6(r,"H_residuals",report) do
            hv=hcat((action*Vector(v) for v in eachcol(V))...)
            residuals=[norm(hv[:,i]-es[i]*V[:,i]) for i in eachindex(es)]
            r["H_residuals"]=residuals;r["orthogonality_error"]=norm(V'*V-I)
            maximum(residuals)<1e-8 && r["orthogonality_error"]<1e-8 || error("H residual/orthogonality failure")
            hv
        end
        path=joinpath(out,"unlabelled.jls")
        r["artifact_sha256"]=stage6(r,"save",report) do
            save_state(path,(;version="o5_v0.0.6",config=cfg,coupling=point,space,E=es,V,HV,
                complete_block_spectrum=length(es)==space.dim))
        end
        r["artifact"]=abspath(path);r["energies"]=es;r["status"]="complete"
    catch ex
        r["status"]="failed";r["error"]=sprint(showerror,ex);rethrow()
    finally
        finish!(r,report,start)
    end
end

function label_worker(config,out)
    cfg,point=settings(config);r=record(cfg,"label",point);start=time_ns();report=joinpath(out,"label.toml")
    try
        old=TOML.parsefile(joinpath(out,"solve.toml"));old["status"]=="complete" || error("solve incomplete")
        path=old["artifact"];file_sha(path)==old["artifact_sha256"] || error("unlabelled artifact changed")
        data=deserialize(path);data.config==cfg && data.coupling==point || error("state/config mismatch")
        space=data.space;es=copy(data.E);V=data.V;HV=data.HV
        groups=energy_clusters(es;tol=cfg["cluster_tolerance"])
        retained=data.complete_block_spectrum ? length(es) : first(last(groups))-1
        r["computed_states"]=length(es);r["closed_window_states"]=retained
        if retained<min(cfg["requested_states"],space.dim)
            r["status"]="needs_more_states";return
        end
        action=stage6(r,"Casimir",report) do
            c2=build_casimir(cfg["n"])
            a,stats=make_action(space,c2.couplings;workers=cfg["workers"],native_threads=cfg["native_threads"])
            r["assembly"]=stats;a
        end
        GC.gc()
        CV=stage6(r,"C2_action",report) do;hcat((action*Vector(v) for v in eachcol(V))...);end
        cvalues=zeros(length(es))
        for ids in groups
            last(ids)>retained && continue
            block=V[:,ids]'*CV[:,ids]
            norm(block-block')<1e-7 || error("projected C2 not Hermitian")
            eig=eigen(Hermitian((block+block')/2))
            V[:,ids]=V[:,ids]*eig.vectors;HV[:,ids]=HV[:,ids]*eig.vectors;CV[:,ids]=CV[:,ids]*eig.vectors
            cvalues[ids]=eig.values
        end
        es=[real(dot(V[:,i],HV[:,i])) for i in 1:retained]
        hc=[norm(HV[:,i]-es[i]*V[:,i]) for i in 1:retained]
        cr=[norm(CV[:,i]-cvalues[i]*V[:,i]) for i in 1:retained]
        r["H_residuals_after_rotation"]=hc;r["C2_residuals"]=cr
        r["orthogonality_error"]=norm(V[:,1:retained]'*V[:,1:retained]-I)
        maximum(hc)<1e-8 && maximum(cr)<1e-6 && r["orthogonality_error"]<1e-8 || error("label residual/orthogonality failure")
        maximum(abs.(cvalues[1:retained].-round.(cvalues[1:retained])))<1e-5 || error("C2 values not quantized")
        perm=sortperm(es)
        r["H_residuals_after_rotation"]=hc[perm];r["C2_residuals"]=cr[perm]
        labelled=joinpath(out,"labelled.jls")
        r["artifact_sha256"]=stage6(r,"save",report) do
            save_state(labelled,(;version="o5_v0.0.6",config=cfg,coupling=point,space,E=es[perm],
                V=V[:,perm],C2=cvalues[1:retained][perm],H_residuals=hc[perm],C2_residuals=cr[perm],
                complete_block_spectrum=data.complete_block_spectrum,source_frame_sha256=old["artifact_sha256"]))
        end
        r["artifact"]=abspath(labelled);r["energies"]=es[perm];r["C2"]=cvalues[1:retained][perm];r["status"]="complete"
    catch ex
        r["status"]="failed";r["error"]=sprint(showerror,ex);rethrow()
    finally
        finish!(r,report,start)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    phase,config,out=ARGS;mkpath(out)
    phase=="solve" ? solve_worker(config,out) : phase=="label" ? label_worker(config,out) : error("unknown phase")
end
