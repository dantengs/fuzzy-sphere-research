#!/usr/bin/env julia
# Dimension-specific diagnostics only. No H^2 contraction and no ED solve.
# Usage: julia --project=. --threads=8 scripts/measure_dimensions.jl RUN_DIRECTORY
using DQCPDMRG, TOML, Serialization, ITensors, ITensorMPS, LinearAlgebra, SHA, Dates
const D = DQCPDMRG
filehash(path) = bytes2hex(sha256(read(path)))

function moments(psi, A, norm2)
    mean = real(inner(psi', A, psi)) / norm2
    second = real(inner(A, psi, A, psi)) / norm2
    raw_variance = second - mean^2
    margin = 1e-10 * max(1.0, abs(second), mean^2)
    valid = all(isfinite, (mean, second, raw_variance)) && raw_variance >= -margin
    (; mean, second, raw_variance, residual=sqrt(max(0.0, raw_variance)), margin, valid)
end

function main()
    length(ARGS)==1 || error("Usage: measure_dimensions.jl RUN_DIRECTORY")
    out=abspath(ARGS[1]); resultpath=joinpath(out,"results.toml")
    original=read(resultpath); data=TOML.parse(String(copy(original)))
    cfg=data["config"]; N=Int(data["N"]); g=Float64(data["g"])
    BLAS.set_num_threads(Int(get(cfg,"blas_threads",1)))
    checks=Dict{String,Bool}(); hashes=Dict{String,String}()
    fresh=Dict{String,Any}(); states=Dict{String,MPS}()
    targets=Dict(t.name=>t for t in D.TARGETS)
    wanted=String.(get(cfg,"targets",[t.name for t in D.TARGETS]))
    required=unique(vcat(["vacuum"],wanted))
    checks["metadata"]=N==get(cfg,"N",nothing) && g==get(cfg,"g",nothing) &&
        get(data,"version",nothing)==D.VERSION_STRING && isfinite(g)
    input_status=get(data,"status","")
    checks["completed_optimization_input"]=input_status in
        ("computed_validation_required","validation_failed","validated_at_recorded_tolerances","dimension_diagnostics_recorded") &&
        !haskey(data,"incomplete_target")
    checks["requested_targets"]=!isempty(wanted) && length(unique(wanted))==length(wanted) &&
        all(haskey(targets,name) for name in wanted)
    checks["required_states_present"]=all(haskey(data["states"],name) &&
        isfile(joinpath(out,name*".mps.jls")) for name in required)
    src=joinpath(@__DIR__,"..","src")
    sourcehashes=Dict(basename(p)=>filehash(p) for p in sort(readdir(src;join=true)) if endswith(p,".jl"))
    checks["model_source_binding"]=get(data,"model_sha256",nothing)==sourcehashes["operator_bridge.jl"]
    if all(values(checks))
        for name in required
            bytes=read(joinpath(out,name*".mps.jls")); hashes[name]=bytes2hex(sha256(bytes))
            states[name]=deserialize(IOBuffer(bytes)); r=data["states"][name]; t=targets[name]
            checks[name*"_checkpoint_binding"]=get(r,"checkpoint_sha256",nothing)==hashes[name]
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
        H=MPO(D.terms_to_opsum(model.H),sites)
        C=MPO(D.terms_to_opsum(model.C2),sites)
        L=MPO(D.terms_to_opsum(model.L2),sites)
        p0=D.mps_parity(states["vacuum"]).mean
        for name in required
            r=data["states"][name]; t=targets[name]; psi=states[name]
            last=r["iterations"][end]; norm2=real(inner(psi,psi))
            checks[name*"_norm"]=isfinite(norm2) && abs(norm2-1)<1e-8
            q=hasqns(psi) ? foldl(+, (flux(A) for A in psi);init=QN()) : nothing
            charges=q===nothing ? Int[] : [val(q,key) for key in ("Ne","Lz","Q13","Q24")]
            checks[name*"_actual_charges"]=charges==[2N,t.m2,t.q1,t.q2]
            if !checks[name*"_norm"] || !checks[name*"_actual_charges"]
                continue
            end
            energy=real(inner(psi',H,psi))/norm2 # Intentionally no H^2.
            cm=moments(psi,C,norm2); lm=moments(psi,L,norm2)
            checks[name*"_energy_finite"]=isfinite(energy)
            checks[name*"_C2_moments_valid"]=cm.valid
            checks[name*"_L2_moments_valid"]=lm.valid
            checks[name*"_recorded_energy"]=isfinite(energy) && abs(energy-last["energy"])<1e-8
            checks[name*"_recorded_C2"]=isfinite(cm.mean) && abs(cm.mean-last["C2"])<1e-8
            checks[name*"_recorded_L2"]=isfinite(lm.mean) && abs(lm.mean-last["L2"])<1e-8
            obs=Dict{String,Any}("norm"=>norm2,"energy"=>energy,
                "C2"=>cm.mean,"C2_residual"=>cm.residual,"C2_variance_raw"=>cm.raw_variance,
                "C2_second_moment"=>cm.second,"C2_variance_roundoff_margin"=>cm.margin,
                "L2"=>lm.mean,"L2_residual"=>lm.residual,"L2_variance_raw"=>lm.raw_variance,
                "L2_second_moment"=>lm.second,"L2_variance_roundoff_margin"=>lm.margin,
                "checkpoint_sha256"=>hashes[name],"actual_charges"=>charges,
                "chi_cap"=>last["chi_cap"],"chi_used"=>maxlinkdim(psi),
                "H_variance_status"=>"not_measured",
                "strict_wavefunction_status"=>"not_assessed_missing_H_variance")
            if t.l==0
                pp=D.mps_parity(psi)
                checks[name*"_parity_finite"]=all(isfinite,(pp.mean,pp.residual,p0)) && abs(p0)>1e-12
                obs["parity"]=Dict("raw"=>pp.mean,"physical"=>pp.mean*sign(p0),"residual"=>pp.residual)
                obs["parity_method"]="sparse QN-block scalar particle-hole contraction"
            end
            if name=="S"
                overlap=abs(inner(states["vacuum"],psi))/sqrt(real(inner(states["vacuum"],states["vacuum"]))*norm2)
                obs["vacuum_overlap"]=overlap
                checks["S_vacuum_overlap_finite"]=isfinite(overlap)
            end
            fresh[name]=obs
            println("DIMENSION_MEASURE $name ",obs);flush(stdout)
        end
    end
    # Never clobber a concurrently advancing optimization/measurement result.
    read(resultpath)==original || error("results changed during dimension measurement; rerun after the writer finishes")
    for (name,hash) in hashes
        checks[name*"_checkpoint_unchanged"]=filehash(joinpath(out,name*".mps.jls"))==hash
    end
    current_sources=Dict(basename(p)=>filehash(p) for p in sort(readdir(src;join=true)) if endswith(p,".jl"))
    checks["source_unchanged"]=current_sources==sourcehashes
    complete=all(haskey(fresh,name) for name in required)
    checks["diagnostics_complete"]=complete
    bound=complete && !isempty(checks) && all(values(checks))
    # `validation` and every existing state/iteration record remain untouched.
    # This table records bound measurements, never a dimension-acceptance pass.
    data["dimension_validation"]=Dict{String,Any}(
        "status"=>bound ? "measurements_bound" : "measurement_binding_failed",
        "complete"=>complete,"measurements_bound"=>bound,"passed"=>false,
        "acceptance_status"=>"not_assessed_use_check_dimensions_py",
        "H_variance_status"=>"not_measured",
        "strict_wavefunction_status"=>"not_assessed_missing_H_variance",
        "checks"=>checks,"failed"=>sort([k for (k,v) in checks if !v]),
        "checkpoint_sha256"=>hashes,"source_sha256"=>sourcehashes,
        "model_sha256"=>get(data,"model_sha256",""),"fresh_diagnostics"=>fresh,
        "measured_at"=>string(now()),"measurement_script_sha256"=>filehash(@__FILE__),
        "input_results_sha256"=>bytes2hex(sha256(original)),
        "optimization_status_at_measurement"=>input_status,
        "method"=>"Recomputed H mean only, C2/L2 first and second moments, sparse scalar parity and S overlap; no H2 contraction and no ED solve")
    data["status"]=bound ? "dimension_diagnostics_recorded" : "dimension_diagnostics_not_bound"
    D.save_result(resultpath,data)
    println("DIMENSION_MEASURE_DONE measurements_bound=$bound complete=$complete failed=",data["dimension_validation"]["failed"])
    bound || exit(2)
end

main()
