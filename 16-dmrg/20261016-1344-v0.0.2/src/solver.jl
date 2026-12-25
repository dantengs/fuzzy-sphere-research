const TARGETS = [
    (name="vacuum",q1=0,q2=0,m2=0,l=0,c=0.0,ordinal=1),
    (name="S",q1=0,q2=0,m2=0,l=0,c=0.0,ordinal=2),
    (name="V",q1=1,q2=1,m2=0,l=0,c=2.0,ordinal=1),
    (name="T14",q1=2,q2=2,m2=0,l=0,c=5.0,ordinal=1),
    (name="current",q1=2,q2=0,m2=2,l=1,c=3.0,ordinal=1),
    (name="stress",q1=0,q2=0,m2=4,l=2,c=0.0,ordinal=1)]

mutable struct SweepPlateauObserver <: AbstractObserver
    previous::Float64
    flat::Int
    tolerance::Float64
    minimum_sweeps::Int
    last_sweep::Int
    offset::Int
    checkpoint_path::String
    checkpoint_meta::Dict{String,Any}
    stop_path::String
    required_flat::Int
    stop_reason::String
    sweep_seconds::Vector{Float64}
    clock::Float64
end
SweepPlateauObserver(previous,flat,tolerance,minimum_sweeps,last_sweep,offset,checkpoint_path,checkpoint_meta,stop_path;required_flat=2)=
    SweepPlateauObserver(previous,flat,tolerance,minimum_sweeps,last_sweep,offset,checkpoint_path,checkpoint_meta,stop_path,
        required_flat,"budget",Float64[],time())
function ITensorMPS.checkdone!(obs::SweepPlateauObserver; kwargs...)
    push!(obs.sweep_seconds,time()-obs.clock)
    e=Float64(kwargs[:energy]); sw=Int(kwargs[:sweep])
    obs.last_sweep=obs.offset+sw
    obs.flat=abs(e-obs.previous)<obs.tolerance ? obs.flat+1 : 0
    obs.previous=e
    if !isempty(obs.checkpoint_path)
        mkpath(dirname(obs.checkpoint_path))
        payload=(psi=kwargs[:psi],meta=merge(obs.checkpoint_meta,Dict("sweep"=>obs.last_sweep,"aux_energy"=>e,"flat"=>obs.flat)))
        open(io->serialize(io,payload),obs.checkpoint_path*".tmp","w")
        mv(obs.checkpoint_path*".tmp",obs.checkpoint_path;force=true)
    end
    obs.clock=time()
    # An optimization stopping rule only; physical/chi validation remains separate.
    if isfile(obs.stop_path)
        obs.stop_reason="stop_file"; return true
    elseif obs.last_sweep>=obs.minimum_sweeps && obs.flat>=obs.required_flat
        obs.stop_reason="plateau"; return true
    end
    false
end

"""
Backend switches introduced in v0.0.2. With four U(1) charges the MPS bond
spaces split into hundreds of tiny QN sectors (the N=8, chi=3072 vacuum holds
only about 1.1e6 stored numbers), so ITensors' per-block contraction overhead,
not floating point work, dominates. `combine_contract` fuses indices before
each block-sparse contraction (off by default until benchmarked on this
machine). `mpo_splitblocks` is ITensorMPS' default.
"""
function configure_backend!(cfg)
    combine=Bool(get(cfg,"combine_contract",false))  # enable per config only after bench_matrix confirms
    if isdefined(ITensors,:enable_combine_contract)
        combine ? ITensors.enable_combine_contract() : ITensors.disable_combine_contract()
    elseif combine
        error("combine_contract=true but this ITensors build has no enable_combine_contract")
    end
    threaded=Bool(get(cfg,"threaded_blocksparse",Threads.nthreads()>1))
    threaded ? ITensors.enable_threaded_blocksparse() : ITensors.disable_threaded_blocksparse()
    Dict{String,Any}("combine_contract"=>combine,
        "threaded_blocksparse"=>ITensors.using_threaded_blocksparse(),
        "mpo_splitblocks"=>Bool(get(cfg,"mpo_splitblocks",true)),
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads())
end

"""Penalty pair (lambda_L, lambda_C) for one target; per-target table overrides globals.
vacuum, V and T14 are the lowest states of their exact charge sectors, so v0.0.2
example configs run them on the bare H (penalties 0) and only certify L2/C2 afterwards."""
function target_penalties(cfg,name)
    λ=Float64(get(cfg,"lambda_L",5.0)); κ=Float64(get(cfg,"lambda_C",5.0))
    table=get(cfg,"penalty_by_target",Dict{String,Any}())
    if haskey(table,name)
        p=table[name]; λ=Float64(get(p,"lambda_L",λ)); κ=Float64(get(p,"lambda_C",κ))
    end
    λ>=0 && κ>=0 || error("penalties must be nonnegative")
    (λ,κ)
end

function observable(psi,A)
    n=real(inner(psi,psi)); mean=real(inner(psi',A,psi))/n
    second=real(inner(A,psi,A,psi))/n
    variance=second-mean^2
    variance >= -1e-7*max(1,abs(second)) || error("negative variance beyond roundoff")
    (;mean,residual=sqrt(max(0.0,variance)),variance)
end

function save_result(path,results)
    open(path*".tmp","w") do io; TOML.print(io,results); end
    mv(path*".tmp",path;force=true)
end

function run_pilot(config_path)
    cfg=TOML.parsefile(config_path); N=Int(cfg["N"]); g=Float64(cfg["g"])
    out=abspath(get(cfg,"out",joinpath(dirname(config_path),"results")))
    mkpath(out); BLAS.set_num_threads(Int(get(cfg,"blas_threads",1)))
    backend=configure_backend!(cfg)
    println("BACKEND $backend");flush(stdout)
    Random.seed!(Int(get(cfg,"seed",2718)))
    model=build_model_terms(N,g)
    checks=operator_term_checks(model)
    println("MODEL N=$N g=$g checks=$checks");flush(stdout)
    sites=GetSites(model.qnd)
    splitmpo=Bool(get(cfg,"mpo_splitblocks",true))
    buildmpo(terms)=MPO(terms_to_opsum(terms),sites;splitblocks=splitmpo)
    t0=time(); H=buildmpo(model.H)
    L=buildmpo(model.L2); C=buildmpo(model.C2)
    λ=Float64(get(cfg,"lambda_L",5.0)); κ=Float64(get(cfg,"lambda_C",5.0))
    auxcache=Dict{Tuple{Float64,Float64},MPO}()
    auxfor(a,b)=get!(auxcache,(a,b)) do
        a==0 && b==0 ? H : buildmpo(SimplifyTerms(model.H+a*model.L2+b*model.C2))
    end
    aux=auxfor(λ,κ)
    println("MPO dimensions H=$(maxlinkdim(H)) L=$(maxlinkdim(L)) C=$(maxlinkdim(C)) aux=$(maxlinkdim(aux)) seconds=$(time()-t0)");flush(stdout)
    dims=Int.(get(cfg,"bond_dimensions",[32,64,128])); sweeps=Int(get(cfg,"sweeps_per_dimension",8))
    cutoff=Float64(get(cfg,"cutoff",1e-12)); weight=Float64(get(cfg,"projector_weight",100.0))
    results=Dict{String,Any}("version"=>VERSION_STRING,"N"=>N,"g"=>g,"started"=>string(now()),
        "config"=>cfg,"mpo_dimensions"=>Dict("H"=>maxlinkdim(H),"L2"=>maxlinkdim(L),"C2"=>maxlinkdim(C),"aux"=>maxlinkdim(aux)),
        "states"=>Dict{String,Any}(),"status"=>"running","julia"=>string(VERSION),"backend"=>backend,
        "scope"=>"finite-N pilot; S parity pending unless explicit validation; no continuum claim")
    model_sha=open(io->bytes2hex(sha256(io)),joinpath(@__DIR__,"operator_bridge.jl"))
    results["model_sha256"]=model_sha
    wanted=get(cfg,"targets",[t.name for t in TARGETS]); states=Dict{String,MPS}()
    oldpath=joinpath(out,"results.toml")
    if isfile(oldpath)
        get(cfg,"resume",false)||error("output already exists; choose a new directory or set resume=true")
        previous=TOML.parsefile(oldpath)
        for key in ("N","g","lambda_L","lambda_C","penalty_by_target","projector_weight","seed","cutoff","sweeps_per_dimension")
            get(previous["config"],key,nothing)==get(cfg,key,nothing)||error("resume physics/solver key changed: $key")
        end
        haskey(previous,"model_sha256") && previous["model_sha256"]!=model_sha && error("model source changed; use new output directory")
        get(previous["config"],"initial_state","product")==get(cfg,"initial_state","product")||error("initial state family changed; use new output directory")
        results["states"]=previous["states"]
    end
    oracles=Dict{Tuple,Any}()
    for (idx,t) in enumerate(TARGETS)
        t.name in wanted || continue
        target=(2N,t.m2,t.q1,t.q2)
        occ=initial_occupations(model.charges,target,Int(get(cfg,"seed",2718))+idx)
        psi=MPS(sites,string.(occ)); records=Any[]
        if get(cfg,"initial_state","product")=="orbital_singlet" && !isfile(joinpath(get(cfg,"warm_start_dir",""),t.name*".mps.jls")) && !isfile(joinpath(get(cfg,"grow_start_dir",""),t.name*".mps.jls"))
            candidate=scalar_seed(model,sites,t.name;seed=Int(get(cfg,"seed",2718))+idx)
            candidate===nothing || (psi=candidate)
        end
        warm=get(cfg,"warm_start_dir","")
        grow=get(cfg,"grow_start_dir","")
        if !isempty(grow) && isfile(joinpath(grow,t.name*".mps.jls"))
            gd=TOML.parsefile(joinpath(grow,"results.toml"))
            gd["N"]+2==N && gd["g"]==g || error("growth seed must have N-2 and the same g")
            haskey(gd,"model_sha256") && gd["model_sha256"]!=model_sha && error("growth seed operator source mismatch")
            gf=joinpath(grow,t.name*".mps.jls"); gh=open(io->bytes2hex(sha256(io)),gf)
            gr=gd["states"][t.name]
            haskey(gr,"checkpoint_sha256") && gr["checkpoint_sha256"]!=gh && error("growth seed SHA mismatch")
            psi=grow_seed(open(deserialize,gf),sites)
            results["growth_seed_"*t.name]=Dict("directory"=>abspath(grow),"checkpoint_sha256"=>gh,
                "from_N"=>gd["N"],"to_N"=>N,"role"=>"DMRG initial guess only; new outer orbital singlets; no ED state")
        end
        if !isempty(warm) && isfile(joinpath(warm,t.name*".mps.jls"))
            wd=TOML.parsefile(joinpath(warm,"results.toml"))
            wd["N"]==N && wd["g"]==g || error("warm-start physical model mismatch")
            haskey(wd,"model_sha256") && wd["model_sha256"]!=model_sha && error("warm-start operator source mismatch")
            wf=joinpath(warm,t.name*".mps.jls")
            wh=open(io->bytes2hex(sha256(io)),wf)
            wr=wd["states"][t.name]
            haskey(wr,"checkpoint_sha256") && wr["checkpoint_sha256"]!=wh && error("warm-start checkpoint SHA mismatch")
            wr["target_charges"]==collect(target)||error("warm-start charge metadata mismatch")
            psi=open(deserialize,wf)
            for i in eachindex(sites); psi[i]=replaceind(psi[i],siteind(psi,i),sites[i]); end
            results["warm_start_"*t.name]=Dict("directory"=>abspath(warm),"checkpoint_sha256"=>wh,
                "role"=>"initial guess only; no convergence history imported")
        end
        λt,κt=target_penalties(cfg,t.name); aux_t=auxfor(λt,κt)
        println("TARGET $(t.name) lambda_L=$λt lambda_C=$κt aux_maxlinkdim=$(maxlinkdim(aux_t))");flush(stdout)
        statepath=joinpath(out,t.name*".mps.jls")
        if haskey(results["states"],t.name) && isfile(statepath)
            oldstate=results["states"][t.name]
            filehash=open(io->bytes2hex(sha256(io)),statepath)
            haskey(oldstate,"checkpoint_sha256") && oldstate["checkpoint_sha256"]!=filehash && error("checkpoint SHA mismatch: $(t.name)")
            psi=open(deserialize,statepath)
            # Rebind serialized physical indices to this invocation's common sites.
            for i in eachindex(sites); psi[i]=replaceind(psi[i],siteind(psi,i),sites[i]); end
            records=Any[results["states"][t.name]["iterations"]...]
            if t.name=="S"
                currentvac=open(io->bytes2hex(sha256(io)),joinpath(out,"vacuum.mps.jls"))
                get(oldstate,"vacuum_checkpoint_sha256","")!=currentvac && empty!(records)
            end
        end
        for (k,dim) in enumerate(dims)
            any(r->r["chi_cap"]==dim,records) && continue
            tm=time()
            # v0.0.1 restarted noise 1e-6 at every chi stage. Two-site DMRG grows
            # the bond without noise, and each noisy sweep cost ~1.45x a clean one.
            noises=k<=Int(get(cfg,"noise_stages",1)) ? Float64.(get(cfg,"noise_schedule",[1e-6,1e-7,1e-8])) : Float64[]
            noise_at(j)=j<=length(noises) ? noises[j] : 0.0
            budget=Int(get(get(cfg,"sweeps_by_chi",Dict()),string(dim),sweeps))
            budget>length(noises) || error("a stage must include zero-noise sweeps")
            final_stage=k==length(dims)
            stage_tol=final_stage ? Float64(get(cfg,"sweep_energy_tolerance",0.0)) :
                Float64(get(cfg,"stage_advance_tolerance",get(cfg,"sweep_energy_tolerance",0.0)))
            stage_min=final_stage ? Int(get(cfg,"minimum_sweeps",6)) :
                Int(get(cfg,"stage_minimum_sweeps",get(cfg,"minimum_sweeps",6)))
            stage_flat=final_stage ? 2 : Int(get(cfg,"stage_required_flat",1))
            swpath=joinpath(out,"sweep_checkpoints",t.name*"_chi$(dim).jls")
            swmeta=Dict{String,Any}("N"=>N,"g"=>g,"target"=>t.name,"chi_cap"=>dim,"lambda_L"=>λt,"lambda_C"=>κt,
                "cutoff"=>cutoff,"projector_weight"=>weight,"model_sha256"=>model_sha,
                "vacuum_checkpoint_sha256"=>t.name=="S" ? open(io->bytes2hex(sha256(io)),joinpath(out,"vacuum.mps.jls")) : "")
            base_sweep=0; previous_energy=Inf; previous_flat=0
            if get(cfg,"resume",false) && isfile(swpath)
                checkpoint=open(deserialize,swpath)
                all(get(checkpoint.meta,key,nothing)==value for (key,value) in swmeta)||error("sweep checkpoint identity mismatch: $swpath")
                base_sweep=Int(checkpoint.meta["sweep"])
                base_sweep<=budget || error("requested stage budget is below saved sweep count")
                psi=checkpoint.psi
                for i in eachindex(sites); psi[i]=replaceind(psi[i],siteind(psi,i),sites[i]); end
                previous_energy=Float64(checkpoint.meta["aux_energy"]);previous_flat=Int(checkpoint.meta["flat"])
                println("RESUME_SWEEP $(t.name) chi=$dim completed=$base_sweep");flush(stdout)
            end
            remaining=budget-base_sweep
            stage_noise=[noise_at(base_sweep+i) for i in 1:remaining]
            stop_path=joinpath(out,"STOP_AFTER_SWEEP")
            observer=SweepPlateauObserver(previous_energy,previous_flat,stage_tol,
                min(stage_min,budget),base_sweep,base_sweep,swpath,swmeta,stop_path;required_flat=stage_flat)
            etol=Float64(get(cfg,"eigsolve_tol",1e-12)); ekry=Int(get(cfg,"eigsolve_krylovdim",8))
            eiter=Int(get(cfg,"eigsolve_maxiter",1))
            if t.name=="S" && remaining>0
                haskey(states,"vacuum")||error("S requires vacuum first")
                _,psi=dmrg(aux_t,[states["vacuum"]],psi;weight,nsweeps=remaining,maxdim=dim,
                    cutoff,noise=stage_noise,observer,outputlevel=1,eigsolve_tol=etol,eigsolve_krylovdim=ekry,eigsolve_maxiter=eiter)
            elseif remaining>0
                _,psi=dmrg(aux_t,psi;nsweeps=remaining,maxdim=dim,cutoff,noise=stage_noise,
                    observer,outputlevel=1,eigsolve_tol=etol,eigsolve_krylovdim=ekry,eigsolve_maxiter=eiter)
            end
            if isfile(stop_path)
                results["status"]="stopped_after_sweep";results["incomplete_target"]=t.name
                results["incomplete_chi"]=dim;results["sweep_checkpoint"]=swpath
                save_result(joinpath(out,"results.toml"),results);return results
            end
            dmrg_seconds=time()-tm
            normalize!(psi)
            td=time(); psinorm=real(inner(psi,psi)); hmean=real(inner(psi',H,psi))/psinorm; hmean_seconds=time()-td
            td=time(); ol=observable(psi,L); l_seconds=time()-td
            td=time(); oc=observable(psi,C); c_seconds=time()-td
            rec=Dict{String,Any}("chi_cap"=>dim,"chi_used"=>maxlinkdim(psi),"energy"=>hmean,
                "L2"=>ol.mean,"L2_residual"=>ol.residual,
                "C2"=>oc.mean,"C2_residual"=>oc.residual,"seconds"=>time()-tm,
                "sweeps_completed"=>observer.last_sweep,"final_noise"=>noise_at(max(observer.last_sweep,1)),
                "stop_reason"=>observer.stop_reason,"final_stage"=>final_stage,"sweep_seconds"=>observer.sweep_seconds,
                "lambda_L"=>λt,"lambda_C"=>κt,"aux_mpo_maxlinkdim"=>maxlinkdim(aux_t),
                "stage_sweep_budget"=>budget,"resumed_sweeps"=>base_sweep,
                "diagnostic_seconds"=>Dict("dmrg"=>dmrg_seconds,"H_mean"=>hmean_seconds,"L2"=>l_seconds,"C2"=>c_seconds),
                "vacuum_overlap"=>t.name=="S" ? abs(inner(states["vacuum"],psi)) : 0.0)
            if get(cfg,"measure_h_variance",true)
                td=time(); hsecond=real(inner(H,psi,H,psi))/psinorm
                hvar=hsecond-hmean^2
                hvar>=-1e-7*max(1,abs(hsecond))||error("negative H variance beyond roundoff")
                rec["H_variance"]=hvar;rec["H_residual"]=sqrt(max(0.0,hvar));rec["H_variance_status"]="measured"
                rec["diagnostic_seconds"]["H_second_moment"]=time()-td
            else
                rec["H_variance_status"]="not_measured"
            end
            rec["seconds"]=time()-tm
            push!(records,rec); println("STATE $(t.name) $rec");flush(stdout)
            results["states"][t.name]=Dict("target_C2"=>t.c,"target_L"=>t.l,"target_charges"=>collect(target),"iterations"=>records)
            open(io->serialize(io,psi),statepath*".tmp","w");mv(statepath*".tmp",statepath;force=true)
            results["states"][t.name]["checkpoint_sha256"]=open(io->bytes2hex(sha256(io)),statepath)
            t.name=="S" && (results["states"][t.name]["vacuum_checkpoint_sha256"]=open(io->bytes2hex(sha256(io)),joinpath(out,"vacuum.mps.jls")))
            save_result(joinpath(out,"results.toml"),results)
        end
        states[t.name]=psi
        open(io->serialize(io,psi),joinpath(out,t.name*".mps.jls"),"w")
        results["states"][t.name]["checkpoint_sha256"]=open(io->bytes2hex(sha256(io)),statepath)
        if t.l==0
            pp=mps_parity(psi)
            p0=t.name=="vacuum" ? pp.mean : results["states"]["vacuum"]["parity"]["raw"]
            results["states"][t.name]["parity"]=Dict("raw"=>pp.mean,"physical"=>pp.mean*sign(p0),"residual"=>pp.residual)
            println("PARITY $(t.name) $(results["states"][t.name]["parity"])");flush(stdout)
        end
        if get(cfg,"ed_oracle",N<=4)
            oracle=get!(oracles,target) do; exact_sector(model,target); end
            candidates=findall(i->abs(oracle.cv[i]-t.c)<1e-7 && abs(oracle.lv[i]-t.l*(t.l+1))<1e-7,eachindex(oracle.E))
            length(candidates)>=t.ordinal||error("missing ED target $(t.name)")
            j=candidates[t.ordinal]; v=mps_coefficients(psi,oracle.configs,sites)
            energy=records[end]["energy"]
            ed=Dict("sector_dim"=>length(v),"energy"=>oracle.E[j],"energy_error"=>energy-oracle.E[j],
                "overlap"=>abs(dot(oracle.U[:,j],v)),"vector_norm"=>norm(v),
                "H_residual"=>norm(oracle.H*v-energy*v),"C2_residual"=>norm(oracle.C*v-t.c*v),
                "L2_residual"=>norm(oracle.L*v-t.l*(t.l+1)*v))
            results["states"][t.name]["ed"]=ed
            if t.l==0
                p=fock_parity(v,oracle.configs,N)
                ed["parity_raw"]=p.mean;ed["parity_residual"]=p.residual
                ed["parity_contraction_error"]=abs(p.mean-results["states"][t.name]["parity"]["raw"])
            end
            println("ED $(t.name) $ed");flush(stdout)
            save_result(joinpath(out,"results.toml"),results)
        end
    end
    if all(haskey(results["states"],x) for x in ("vacuum","current","stress"))
        energy(x)=results["states"][x]["iterations"][end]["energy"]
        e0=energy("vacuum"); gj=energy("current")-e0; gt=energy("stress")-e0
        summary=Dict{String,Any}("current_gap"=>gj,"stress_gap"=>gt,"stress_current_mismatch"=>2gt/gj-3)
        for x in ("V","S","T14")
            haskey(results["states"],x)||continue
            gap=energy(x)-e0
            summary[x]=Dict("gap"=>gap,"delta_current"=>2gap/gj,"delta_stress"=>3gap/gt)
        end
        results["dimensions"]=summary
    end
    results["status"]="computed_validation_required";results["finished"]=string(now())
    save_result(joinpath(out,"results.toml"),results); results
end
