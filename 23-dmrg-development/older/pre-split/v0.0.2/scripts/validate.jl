using DQCPDMRG, TOML, Serialization, ITensors, ITensorMPS, LinearAlgebra, SHA, Dates
const D = DQCPDMRG
filehash(path) = bytes2hex(sha256(read(path)))

function main()
    out=abspath(ARGS[1]); resultpath=joinpath(out,"results.toml")
    original=read(resultpath); data=TOML.parse(String(copy(original)))
    cfg=data["config"]; N=Int(data["N"]); g=Float64(data["g"])
    BLAS.set_num_threads(Int(get(cfg,"blas_threads",1)))
    checks=Dict{String,Bool}(); hashes=Dict{String,String}()
    fresh=Dict{String,Any}(); states=Dict{String,MPS}()
    targets=Dict(t.name=>t for t in D.TARGETS)
    wanted=String.(get(cfg,"targets",[t.name for t in D.TARGETS]))
    checks["metadata"]=N==get(cfg,"N",nothing) && g==get(cfg,"g",nothing) &&
        get(data,"version",nothing)==D.VERSION_STRING && isfinite(g)
    checks["requested_targets"]=!isempty(wanted) && length(unique(wanted))==length(wanted) &&
        all(haskey(targets,name) for name in wanted)
    required=unique(vcat(["vacuum"],wanted))
    checks["required_states_present"]=all(haskey(data["states"],name) &&
        isfile(joinpath(out,name*".mps.jls")) for name in required)
    checks["ed_available"]=!get(cfg,"ed_oracle",N<=4) || N<=4
    sourcepaths=sort(readdir(joinpath(@__DIR__,"..","src");join=true))
    sourcehashes=Dict(basename(p)=>filehash(p) for p in sourcepaths if endswith(p,".jl"))
    checks["model_source_binding"]=!haskey(data,"model_sha256") ||
        data["model_sha256"]==sourcehashes["operator_bridge.jl"]
    if all(values(checks))
        for name in required
            bytes=read(joinpath(out,name*".mps.jls")); hashes[name]=bytes2hex(sha256(bytes))
            states[name]=deserialize(IOBuffer(bytes)); r=data["states"][name]; t=targets[name]
            checks[name*"_checkpoint_binding"]=!haskey(r,"checkpoint_sha256") || r["checkpoint_sha256"]==hashes[name]
            checks[name*"_metadata"]=get(r,"target_charges",[])==[2N,t.m2,t.q1,t.q2] &&
                get(r,"target_L",nothing)==t.l && get(r,"target_C2",nothing)==t.c &&
                !isempty(get(r,"iterations",[])) && length(states[name])==4N
        end
    end
    if all(values(checks))
        sites=siteinds(states["vacuum"])
        for psi in values(states), i in eachindex(sites)
            psi[i]=replaceind(psi[i],siteind(psi,i),sites[i])
        end
        model=D.build_model_terms(N,g); D.operator_term_checks(model)
        H=MPO(D.terms_to_opsum(model.H),sites); C=MPO(D.terms_to_opsum(model.C2),sites)
        L=MPO(D.terms_to_opsum(model.L2),sites)
        p0=D.mps_parity(states["vacuum"]).mean; oracles=Dict{Tuple,Any}()
        for name in required
            r=data["states"][name]; t=targets[name]; psi=states[name]
            records=r["iterations"]; last=records[end]; n=real(inner(psi,psi))
            checks[name*"_norm"]=isfinite(n) && abs(n-1)<1e-8
            q=hasqns(psi) ? foldl(+, (flux(A) for A in psi);init=QN()) : nothing
            actualcharges=q===nothing ? Int[] : [val(q,key) for key in ("Ne","Lz","Q13","Q24")]
            checks[name*"_actual_charges"]=actualcharges==[2N,t.m2,t.q1,t.q2]
            oh=D.observable(psi,H); oc=D.observable(psi,C); ol=D.observable(psi,L)
            obs=Dict{String,Any}("norm"=>n,"energy"=>oh.mean,"H_residual"=>oh.residual,
                "H_variance"=>oh.variance,"C2"=>oc.mean,"C2_residual"=>oc.residual,
                "L2"=>ol.mean,"L2_residual"=>ol.residual,"checkpoint_sha256"=>hashes[name])
            obs["actual_charges"]=actualcharges; fresh[name]=obs
            checks[name*"_recorded_energy"]=abs(oh.mean-last["energy"])<1e-8
            checks[name*"_labels"]=abs(oc.mean-t.c)<1e-6 && abs(ol.mean-t.l*(t.l+1))<1e-6
            checks[name*"_residuals"]=maximum((oh.residual,oc.residual,ol.residual))<1e-4
            caps=Int.(get(cfg,"bond_dimensions",[32,64,128]))
            checks[name*"_requested_cap_complete"]=!isempty(caps) && last["chi_cap"]==caps[end]
            checks[name*"_bond_convergence"]=length(records)>=2 &&
                records[end-1]["chi_cap"]<last["chi_cap"] && abs(oh.mean-records[end-1]["energy"])<1e-6
            if name=="S"
                overlap=abs(inner(states["vacuum"],psi))/sqrt(real(inner(states["vacuum"],states["vacuum"]))*n)
                obs["vacuum_overlap"]=overlap; checks["S_vacuum_orthogonality"]=overlap<1e-6
            end
            if t.l==0
                p=D.mps_parity(psi); expected=name=="V" ? -1.0 : 1.0
                parity=Dict("raw"=>p.mean,"physical"=>p.mean*sign(p0),"residual"=>p.residual)
                obs["parity"]=parity; r["parity"]=parity
                checks[name*"_parity"]=abs(p.mean*sign(p0)-expected)<1e-6 && p.residual<1e-3
            end
            if get(cfg,"ed_oracle",N<=4)
                target=(2N,t.m2,t.q1,t.q2)
                oracle=get!(oracles,target) do; D.exact_sector(model,target); end
                ids=findall(i->abs(oracle.cv[i]-t.c)<1e-7 &&
                    abs(oracle.lv[i]-t.l*(t.l+1))<1e-7,eachindex(oracle.E))
                sort!(ids;by=i->oracle.E[i])
                length(ids)>=t.ordinal || error("missing independent ED target $name")
                chosen=ids[t.ordinal]; exactenergy=oracle.E[chosen]
                equalids=[i for i in ids if abs(oracle.E[i]-exactenergy)<1e-9]; W=oracle.U[:,equalids]
                # Resolve parity only inside a genuine ED degeneracy; compare to
                # the whole matching subspace, never an arbitrary basis column.
                if t.l==0 && length(equalids)>1
                    cfids=Dict(b=>i for (i,b) in enumerate(oracle.configs)); PW=zero(W)
                    for (j,b) in enumerate(oracle.configs)
                        c,s=D.ph_image(b,N); PW[cfids[c],:]=s .* W[j,:]
                    end
                    P=eigen(Symmetric(W'*PW)); expectedraw=(name=="V" ? -1.0 : 1.0)*sign(p0)
                    keep=findall(x->abs(x-expectedraw)<1e-7,P.values); W=W*P.vectors[:,keep]
                end
                v=D.mps_coefficients(psi,oracle.configs,sites)
                ed=Dict{String,Any}("sector_dim"=>length(v),"energy"=>exactenergy,
                    "energy_error"=>oh.mean-exactenergy,"overlap"=>norm(W'*v),
                    "overlap_kind"=>"same_energy_L_C2_and_scalar_parity_subspace",
                    "matched_subspace_dimension"=>size(W,2),"vector_norm"=>norm(v),
                    "H_residual"=>norm(oracle.H*v-oh.mean*v),"C2_residual"=>norm(oracle.C*v-t.c*v),
                    "L2_residual"=>norm(oracle.L*v-t.l*(t.l+1)*v),
                    "selected_irrep_ordinal"=>t.ordinal,"lowest_in_requested_irrep"=>t.ordinal==1)
                if t.l==0
                    fp=D.fock_parity(v,oracle.configs,N); ed["parity_raw"]=fp.mean; ed["parity_residual"]=fp.residual
                    checks[name*"_parity_independent"]=abs(obs["parity"]["raw"]-fp.mean)<1e-10
                end
                checks[name*"_ED_energy"]=abs(ed["energy_error"])<1e-8
                checks[name*"_ED_wavefunction"]=abs(ed["vector_norm"]-1)<1e-8 && ed["overlap"]>1-1e-7
                checks[name*"_ED_residuals"]=maximum(ed[k] for k in ("H_residual","C2_residual","L2_residual"))<1e-6
                r["ed"]=ed; obs["ed"]=ed
            end
            println("VALIDATE $name ",obs); flush(stdout)
        end
        if all(haskey(fresh,x) for x in ("vacuum","current","stress"))
            checks["positive_calibration_gaps"]=fresh["current"]["energy"]>fresh["vacuum"]["energy"] &&
                fresh["stress"]["energy"]>fresh["vacuum"]["energy"]
        end
    end
    read(resultpath)==original || error("results changed during validation; retry after the run finishes")
    for (name,sha) in hashes
        filehash(joinpath(out,name*".mps.jls"))==sha || error("checkpoint changed during validation: $name")
    end
    for (name,sha) in sourcehashes
        checks["source_unchanged_"*name]=filehash(joinpath(@__DIR__,"..","src",name))==sha
    end
    passed=!isempty(checks) && all(values(checks))
    if passed
        for (name,sha) in hashes; data["states"][name]["checkpoint_sha256"]=sha; end
        data["model_sha256"]=sourcehashes["operator_bridge.jl"]
    end
    data["validation"]=Dict("checks"=>checks,"passed"=>passed,
        "failed"=>sort([k for (k,v) in checks if !v]),"checkpoint_sha256"=>hashes,
        "source_sha256"=>sourcehashes,"fresh_diagnostics"=>fresh,"validated_at"=>string(now()),
        "method"=>"recomputed from checkpoint bytes; independent raw-H ED when configured")
    data["status"]=passed ? "validated_at_recorded_tolerances" : "validation_failed"
    D.save_result(resultpath,data)
    println("VALIDATION passed=$passed failed=",data["validation"]["failed"])
    passed || exit(2)
end
main()
