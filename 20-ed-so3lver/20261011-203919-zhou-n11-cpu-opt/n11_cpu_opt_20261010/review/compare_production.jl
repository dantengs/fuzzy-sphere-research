# Compare actual baseline and optimized production results in their saved gauges.
# Usage: julia compare_production.jl BASELINE_RESULTS NEW_RESULTS a b OUTPUT.toml
include(joinpath(@__DIR__, "compare_results.jl"))
rows(A) = [collect(A[i, :]) for i in axes(A, 1)]

function compare_production(args)
    length(args) == 5 || error("BASELINE_RESULTS NEW_RESULTS a b OUTPUT.toml")
    oldroot, newroot = abspath.(args[1:2]); a,b=parse.(Int,args[3:4]); output=abspath(args[5])
    oldroot != newroot || error("Self comparison forbidden")
    ispath(output) && error("Preserve previous review")
    metrics=Dict{String,Any}(); maps=Dict{Int,Matrix{Float64}}(); inputs=Dict{String,String}()
    producer_codes=Dict{String,String}();target_shas=Dict{Tuple{String,Int},String}();physical=Dict{String,String}()
    function readat(root,path)
        inputs[joinpath(root,path)]=digest(joinpath(root,path,"payload.jls"))
        checked(joinpath(root,path))
    end
    name(l)="s$(a)_s$(b)_L$l"
    for l in 0:3
        path=joinpath("targets",name(l)*".ckpt")
        x,y=readat(oldroot,path),readat(newroot,path)
        for (label,root,q) in (("baseline",oldroot,x),("optimized",newroot,y))
            get!(producer_codes,label,q.code_sha)==q.code_sha || error("Mixed producer release")
            target_shas[(label,l)]=inputs[joinpath(root,path)]
        end
        (x.a,x.b,x.l)==(y.a,y.b,y.l)==(a,b,l) || error("Target identity")
        x.source_run_sha==y.source_run_sha && x.basis_sha==y.basis_sha || error("Target physical identity")
        get!(physical,"source_run_sha256",x.source_run_sha)==x.source_run_sha || error("Mixed source runs")
        get!(physical,"basis_sha256",x.basis_sha)==x.basis_sha || error("Mixed source bases")
        size(x.V)==size(y.V) || error("Target returned-window dimension differs")
        near!(metrics,"L$l energies",x.E,y.E;atol=1e-7,rtol=0.)
        for q in (x,y)
            q.status=="guarded_lowest_window" || error("Unguarded target")
            all(v->isfinite(v)&&0<=v<=1e-6,q.d.rh) && all(v->isfinite(v)&&0<=v<=1e-6,q.d.rc) || error("Target residual")
            norm(q.V'*q.V-I)<=1e-6 || error("Target orthogonality")
        end
        O=y.V'*x.V
        minimum(svdvals(O))>=1-1e-5 || error("Target complete subspace differs")
        # Forbid mapping across physically distinct energy/C2 sectors.
        near!(metrics,"L$l mapped C2",Diagonal(x.d.C2),O'*Diagonal(y.d.C2)*O;atol=1e-5,rtol=0.)
        near!(metrics,"L$l mapped H",Diagonal(x.E),O'*Diagonal(y.E)*O;atol=1e-5,rtol=0.)
        forbidden=[abs(y.E[i]-x.E[j])>1e-7 || abs(y.d.C2[i]-x.d.C2[j])>1e-5 for i in eachindex(y.E),j in eachindex(x.E)]
        maximum(abs.(O.*forbidden);init=0.)<=1e-5 || error("Gauge map mixes resolved energy/C2 blocks")
        maps[l]=O;metrics["L$l minimum_subspace_singular_value"]=minimum(svdvals(O))
        x=nothing;y=nothing;GC.gc()
    end
    for li in 0:2, lf in (li==0 ? [1] : [li-1,li,li+1])
        path=joinpath("kk/edges",name(li)*"_to_L$lf.ckpt")
        x,y=readat(oldroot,path),readat(newroot,path); tag="L$(li)_to_L$lf"
        for (label,q) in (("baseline",x),("optimized",y))
            q.identity.code_sha==producer_codes[label] || error("Edge/target producer code differs")
            q.identity.target_sha==target_shas[(label,lf)] || error("Edge refers to another target payload")
        end
        x.identity.source_sha==y.identity.source_sha || error("Source gauge changed")
        near!(metrics,"$tag source E",x.source_E,y.source_E;atol=0.,rtol=0.)
        near!(metrics,"$tag source C2",x.source_C2,y.source_C2;atol=0.,rtol=0.)
        for i in 1:2
            near!(metrics,"$tag candidate $i",x.overlaps[i],maps[lf]'*y.overlaps[i];atol=1e-7,rtol=1e-8)
        end
        near!(metrics,"$tag image Gram",x.image_gram,y.image_gram;atol=1e-7,rtol=1e-8)
        li==lf && near!(metrics,"$tag source-target gauge",x.basis_overlap,maps[lf]'*y.basis_overlap;atol=1e-6,rtol=0.)
    end
    channels=Any[]
    for l in 0:2
        path=joinpath("kk/projections",name(l)*".ckpt")
        x,y=readat(oldroot,path),readat(newroot,path)
        x.source_sha==y.source_sha || error("Projection source gauge")
        near!(metrics,"L$l source energies",x.source_E,y.source_E;atol=0.,rtol=0.)
        near!(metrics,"L$l coefficients",x.calibration.coefficients,y.calibration.coefficients;atol=1e-5,rtol=0.)
        abs(x.calibration.alpha-y.calibration.alpha)<=1e-10 || error("Calibration alpha differs")
        [t for (t,_) in x.threshold_channels]==[t for (t,_) in y.threshold_channels]==[.05,.1,.25,.5] || error("All four thresholds required")
        for ((threshold,xc),(_,yc)) in zip(x.threshold_channels,y.threshold_channels)
            length(xc)==length(yc) || error("Casimir channel inventory")
            for (u,v) in zip(xc,yc)
                u.C2==v.C2 && u.source_ids==v.source_ids && u.excluded_ids==v.excluded_ids && u.missing_L==v.missing_L || error("Source coverage changed")
                u.status==v.status || error("Coverage status differs")
                isempty(u.excluded_ids)&&isempty(u.missing_L)&&u.Q!==nothing&&v.Q!==nothing || error("Incomplete original source coverage")
                u.Q===nothing && v.Q===nothing && continue
                size(u.Q)==size(v.Q) || error("Low-K projector rank differs")
                tag="L$(l)_C2$(u.C2)_threshold$threshold"
                near!(metrics,"$tag K2",u.K2,v.K2;atol=1e-7,rtol=1e-8)
                near!(metrics,"$tag projector",u.Q*u.Q',v.Q*v.Q';atol=1e-6,rtol=0.)
                near!(metrics,"$tag energies",u.energies,v.energies;atol=1e-7,rtol=0.)
                near!(metrics,"$tag K2 eigenvalues",u.k2_values,v.k2_values;atol=1e-7,rtol=1e-8)
                R=v.Q'*u.Q
                near!(metrics,"$tag projected H",Diagonal(u.energies),R'*Diagonal(v.energies)*R;atol=1e-6,rtol=0.)
                H=Diagonal(x.source_E[u.source_ids]);ux=H*u.Q-u.Q*Diagonal(u.energies);vx=H*v.Q-v.Q*Diagonal(v.energies)
                near!(metrics,"$tag Hmix leakage",ux,vx*R;atol=1e-6,rtol=0.)
                near!(metrics,"$tag reported Hmix ref",u.energy_mixing_residual,[norm(ux[:,i]) for i in axes(ux,2)];atol=1e-10,rtol=1e-9)
                near!(metrics,"$tag reported Hmix new",v.energy_mixing_residual,[norm(vx[:,i]) for i in axes(vx,2)];atol=1e-10,rtol=1e-9)
                push!(channels,Dict("L"=>l,"C2"=>u.C2,"threshold"=>threshold,"source_indices"=>u.source_ids,
                    "source_sha"=>x.source_sha,"reference_Q"=>rows(u.Q),"optimized_Q"=>rows(v.Q),"new_to_reference_rotation"=>rows(R),
                    "reference_energies"=>u.energies,"optimized_energies"=>v.energies))
            end
        end
    end
    report=Dict("status"=>"actual_production_array_subspace_projector_equivalence_pass","pair"=>[a,b],
        "baseline_root"=>oldroot,"optimized_root"=>newroot,"metrics"=>metrics,"projection_channels"=>channels,
        "input_payload_sha256"=>inputs,"producer_code_sha256"=>producer_codes,"physical_identity"=>physical,"reviewer_sha256"=>digest(@__FILE__),"OPE_validated"=>false)
    mkpath(dirname(output));open(io->TOML.print(io,report;sorted=true),output,"w")
    println("ACTUAL_PRODUCTION_COMPARISON_PASS ",output)
end
if abspath(PROGRAM_FILE) == (@__FILE__)
    compare_production(ARGS)
end
