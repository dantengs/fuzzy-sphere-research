include(joinpath(@__DIR__,"common.jl"))
function read_labelled(folder)
    receipt=TOML.parsefile(joinpath(folder,"label.toml"))
    receipt["status"]=="complete" || error("labelled block not accepted")
    file_sha(receipt["artifact"])==receipt["artifact_sha256"] || error("labelled artifact hash differs")
    data=deserialize(receipt["artifact"])
    maximum(data.H_residuals)<1e-8 && maximum(data.C2_residuals)<1e-6 || error("unaccepted state residuals")
    data,receipt
end
function lowest_unique(data,c2)
    ids=findall(abs.(data.C2.-c2).<1e-5);isempty(ids) && error("required C2=$c2 state missing")
    length(ids)>1 && abs(data.E[ids[2]]-data.E[ids[1]])<1e-8 && error("lowest C2=$c2 energy not a unique state")
    first(ids)
end
function transition_action(source,target,observable,cfg)
    sgop=BuildSegOperators(source.space.sgsp,target.space.sgsp,observable.couplings;
        ident_seg=[1,2,3],num_th=cfg["native_threads"],disp_std=false)
    op,stats=build_cached_rectangular(source.space,target.space,observable.couplings,sgop;num_th=1)
    p=prepare_action(op)
    a=cfg["workers"]==1 ? p : thread_action(p;workers=cfg["workers"])
    a,stats
end
function run_ope(kind,source_dir,target_dir,out)
    source,sreceipt=read_labelled(source_dir);target,treceipt=read_labelled(target_dir)
    cfg=source.config;point=source.coupling
    FuzzifiED.ElementType=Float64;FuzzifiED.NumThreads=cfg["native_threads"];FuzzifiED.SilentStd=true
    FuzzifiED.ObsMomIncr=true;BLAS.set_num_threads(1)
    source.coupling==target.coupling || error("coupling differs between OPE sides")
    source.config["n"]==target.config["n"] || error("N differs")
    source.space.ltot==target.space.ltot==0 || error("raw scalar OPE requires L0 on both sides")
    r=record(cfg,"ope_"*kind,point);start=time_ns();report=joinpath(out,kind*".toml")
    r["source_frame_sha256"]=sreceipt["artifact_sha256"];r["target_frame_sha256"]=treceipt["artifact_sha256"]
    try
        n=cfg["n"]
        if kind=="neutral_phi"
            (cfg["q1"],cfg["p"],target.config["q1"],target.config["p"])==(0,0,1,1) || error("wrong sectors")
            ids=findall(abs.(source.C2).<1e-5)
            length(ids)>=2 || error("vacuum and S missing")
            ids[1]==argmin(source.E) || error("lowest neutral state is not singlet")
            if n>=4 && length(ids)<4;error("raw S-prime candidate/partner not covered; need more states");end
            ids=ids[1:min(4,length(ids))];target_id=lowest_unique(target,2.)
            for i in ids
                count(j->abs(source.E[j]-source.E[i])<1e-8 && abs(source.C2[j])<1e-5,eachindex(source.E))==1 || error("singlet state ambiguous")
            end
        elseif kind=="phi_tensor"
            (cfg["q1"],cfg["p"],target.config["q1"],target.config["p"])==(1,1,2,0) || error("wrong sectors")
            ids=[lowest_unique(source,2.)];target_id=lowest_unique(target,5.)
        else
            error("unknown OPE transition")
        end
        amplitudes=stage6(r,"forward_transition",report) do
            op,stats=transition_action(source,target,build_vector_plus(n),cfg)
            r["forward_assembly"]=stats
            [dot(target.V[:,target_id],op*source.V[:,i]) for i in ids]
        end
        GC.gc()
        reverse=stage6(r,"reverse_transition",report) do
            op,stats=transition_action(target,source,build_vector_minus(n),cfg)
            r["reverse_assembly"]=stats
            state=op*target.V[:,target_id]
            [dot(source.V[:,i],state) for i in ids]
        end
        err=maximum(abs.(amplitudes.-conj.(reverse)))
        err<1e-9*max(1,maximum(abs,amplitudes)) || error("forward/reverse amplitudes disagree")
        r["adjoint_amplitude_error"]=err;r["amplitudes_real"]=real.(amplitudes)
        r["amplitudes_imag"]=imag.(amplitudes)
        r["source_indices"]=ids;r["source_energies"]=source.E[ids];r["source_C2"]=source.C2[ids]
        r["target_index"]=target_id;r["target_energy"]=target.E[target_id];r["target_C2"]=target.C2[target_id]
        r["operator"]="Oplus spatial l0 = sum(cdag_plus*c_s + cdag_s*c_minus)/(n*sqrt(4pi))"
        r["kind"]="raw finite-N microscopic normalized estimator; no KK projection"
        if kind=="neutral_phi"
            abs(amplitudes[1])>1e-12 || error("vanishing vacuum/vector normalization")
            r["lambda_phi_phi_S_raw"]=abs(amplitudes[2]/amplitudes[1])
            if length(ids)>=3;r["lambda_phi_phi_Sprime_raw_candidate"]=abs(amplitudes[3]/amplitudes[1]);end
            if length(ids)>=4
                r["lambda_phi_phi_Sprime_raw_partner"]=abs(amplitudes[4]/amplitudes[1])
                r["Sprime_two_state_norm"]=hypot(abs(amplitudes[3]/amplitudes[1]),abs(amplitudes[4]/amplitudes[1]))
            end
        end
        r["status"]="complete"
    catch ex
        r["status"]="failed";r["error"]=sprint(showerror,ex);rethrow()
    finally
        finish!(r,report,start)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    kind,source,target,out=ARGS;mkpath(out);run_ope(kind,source,target,out)
end
