# Independent follow-up to a completed N8 run. Saved target/stress/vector spectra
# are read only; only the neutral L=0 source window is solved again.
include("n8_pipeline.jl")

function refinement_saved(path,sector)
    a=open(deserialize,path)
    a.model=="dqcp" && a.N==8 && a.sector==sector && a.theta==-0.8904 ||
        error("baseline metadata mismatch: $path")
    (;E=a.E,V=a.V,C2=a.C2,C2_residuals=a.C2_residuals,residuals=a.residuals,
      info=(absolute_residuals=a.absolute_residuals,window_cutoff=a.window_cutoff,
            guard_states=a.guard_states,window_closed=a.guard_states>=2))
end

function refinement_audit(s,p,theta;name)
    size(s.V,1)==size(first(p.family.terms),1) || error("$name basis dimension mismatch")
    HV=apply(at(p.family,theta),s.V); CV=apply(p.observables.C2,s.V)
    h=[norm(HV[:,i]-s.E[i]*s.V[:,i]) for i in eachindex(s.E)]
    c=[norm(CV[:,i]-s.C2[i]*s.V[:,i]) for i in eachindex(s.E)]
    gram=norm(s.V'*s.V-I)
    maximum(h;init=0)<2e-7 && maximum(c;init=0)<2e-5 && gram<2e-7 ||
        error("$name saved/new vectors fail current native basis consistency: H=$(maximum(h)), C2=$(maximum(c)), Gram=$gram")
    Dict("absolute_H_residuals"=>h,"C2_residuals"=>c,"orthogonality_defect"=>gram)
end

function run_dqcp_window_refinement(baseline_output,output)
    baseline_output=abspath(baseline_output); output=abspath(output)
    baseline_output!=output || error("OUT must differ from BASELINE_OUT")
    mkpath(output); BLAS.set_num_threads(1)
    started=time(); timings=Dict{String,Float64}()
    function measured(f,label)
        println((stage=label,event="start"));flush(stdout);t=time()
        value=f();timings[label]=time()-t
        println((stage=label,event="done",seconds=timings[label]));flush(stdout);value
    end
    baseline_summary=TOML.parsefile(joinpath(baseline_output,"summary.toml"))
    source=refinement_saved(joinpath(baseline_output,"scalar.jls"),"scalar")
    descendant=refinement_saved(joinpath(baseline_output,"descendant.jls"),"descendant")
    target=refinement_saved(joinpath(baseline_output,"descendant_expanded.jls"),"descendant")
    stress=refinement_saved(joinpath(baseline_output,"stress.jls"),"stress")
    vector=refinement_saved(joinpath(baseline_output,"vector.jls"),"vector")
    target.info.guard_states>=2 || error("saved target window lacks two guards")
    all(maximum(s.info.absolute_residuals;init=0)<2e-7 &&
        maximum(s.C2_residuals;init=0)<2e-5 for s in (source,descendant,target,stress,vector)) ||
        error("saved baseline spectrum has unresolved H/C2 residuals")
    prepare,theta=model_preparation("dqcp",8)
    scalar_space=measured(()->prepare(0),"prepare_scalar")
    target_space=measured(()->prepare(1),"prepare_descendant")
    vector_space=measured(()->prepare(0;vector=true),"prepare_vector")
    audits=Dict{String,Any}()
    for (name,s,p) in (("saved_scalar",source,scalar_space),("saved_descendant",descendant,target_space),
                        ("saved_target_expanded",target,target_space),("saved_vector",vector,vector_space))
        audits[name]=measured(()->refinement_audit(s,p,theta;name),"audit_"*name)
    end
    # L=2 is deliberately not rebuilt. Its energies/vectors and recorded residuals
    # are reused solely as the unchanged stress normalization from the prior run.
    candidates=measured(()->physical_candidates("dqcp",scalar_space,target_space),"physical_candidates")
    baseline=measured(()->scalar_projection(candidates,source,descendant,stress,theta,"dqcp"),"baseline_calibration")
    isfinite(real(baseline.raw_scale)) && isfinite(imag(baseline.raw_scale)) || error("nonfinite baseline calibration")
    abs(baseline.alpha-baseline_summary["alpha"])<1e-9 || error("stress normalization differs from saved baseline")
    alpha=baseline.alpha; E0=baseline.E0
    target_cut_delta=alpha*(target.info.window_cutoff-E0)
    target_cut_delta>6.5 || error("saved target does not cover both requested source windows")
    O=measured(()->vector_insertion("dqcp",scalar_space,vector_space),"vector_insertion")
    phis=channel(vector,2); isempty(phis) && error("saved charged vector primary missing")
    phi=vector.V[:,first(phis)]
    references=source.V[:,[baseline.vacuum,baseline.singlet]]
    reference_full=apply(scalar_space.U,references)
    function ope(vacuum,singlet)
        denominator=dot(phi,apply(O,vacuum)); numerator=dot(phi,apply(O,singlet))
        all(isfinite,(real(denominator),imag(denominator),real(numerator),imag(numerator))) ||
            error("nonfinite physical vector matrix element")
        abs(denominator)>1e-12 || error("physical vacuum-to-vector OPE denominator vanishes")
        (;value=abs(numerator/denominator),denominator_abs=abs(denominator),numerator_abs=abs(numerator))
    end
    baseline_ope=ope(references[:,1],references[:,2])
    abs(baseline_ope.value-baseline_summary["ope_original"])<2e-8 ||
        error("saved OPE disagrees in rebuilt source/charged bases")
    function describe_projection(s,r)
        Q=r.raw.lifted; Qfull=apply(scalar_space.U,Q)
        fidelity=abs2.(Qfull'*reference_full)
        iv=argmax(fidelity[:,1]); weights=copy(fidelity[:,2]);weights[iv]=-Inf
        is=argmax(weights)
        fidelity[iv,1]>0.5 && fidelity[is,2]>0.5 || error("projection loses identifiable vacuum/S")
        source_full=apply(scalar_space.U,s.V[:,r.scalars])
        source_fidelity=abs2.(source_full'*reference_full)
        sv=argmax(source_fidelity[:,1]); ss=argmax(source_fidelity[:,2])
        sv!=ss && min(source_fidelity[sv,1],source_fidelity[ss,2])>0.99 ||
            error("new source window does not retain baseline vacuum/S")
        measured_ope=ope(Q[:,iv],Q[:,is])
        original_ope=ope(s.V[:,r.scalars[sv]],s.V[:,r.scalars[ss]])
        energies=r.raw.projection.states.E
        HQ=apply(at(scalar_space.family,theta),Q);CQ=apply(scalar_space.observables.C2,Q)
        hres=[norm(HQ[:,i]-(r.E0+energies[i])*Q[:,i]) for i in eachindex(energies)]
        cres=[norm(CQ[:,i]) for i in eachindex(energies)]
        maximum(cres;init=0)<2e-5 || error("projected state leaves singlet Casimir channel")
        Dict{String,Any}("source_states"=>length(s.E),"singlet_dimension"=>length(r.scalars),
            "singlet_energies"=>s.E[r.scalars],"singlet_dimensions"=>alpha.*(s.E[r.scalars].-E0),
            "target_singlet_dimension"=>length(r.vectors),"K_shape"=>collect(size(r.raw.K)),
            "K2_eigenvalues"=>r.raw.projection.k2_eigenvalues,"K2_norm"=>norm(r.raw.K2),
            "K2_nontrivial"=>norm(r.raw.K2)>1e-8,"retained_rank"=>size(Q,2),
            "discarded_rank"=>length(r.scalars)-size(Q,2),"K2_threshold"=>0.25,
            "projected_gaps"=>energies,"projected_dimensions"=>alpha.*energies,
            "projection_H_residuals_full_sector"=>hres,"projection_C2_residuals"=>cres,
            "matched_vacuum_index"=>iv,"matched_singlet_index"=>is,
            "vacuum_fidelity"=>fidelity[iv,1],"singlet_fidelity"=>fidelity[is,2],
            "source_vacuum_fidelity"=>source_fidelity[sv,1],"source_singlet_fidelity"=>source_fidelity[ss,2],
            "matched_projected_singlet_gap"=>energies[is]-energies[iv],
            "ope_original"=>original_ope.value,"ope_projected"=>measured_ope.value,
            "ope_denominator_abs"=>measured_ope.denominator_abs,"ope_numerator_abs"=>measured_ope.numerator_abs,
            "raw_calibration"=>r.raw_calibration,"source_window_cutoff"=>get(s.info,:window_cutoff,NaN),
            "guard_states"=>get(s.info,:guard_states,0),"solved_states"=>get(s.info,:solved_states,length(s.E)),
            "window_closed"=>get(s.info,:window_closed,false))
    end
    base_expanded=scalar_projection(candidates,source,target,stress,theta,"dqcp";raw_scale=baseline.raw_scale)
    descriptions=Dict{String,Any}("baseline"=>describe_projection(source,base_expanded))
    results=Dict{String,Any}(); windows=Dict{String,Any}();cache=SpectrumCache(scalar_space.family)
    function solve_source(delta)
        tag="source_delta_"*replace(string(delta),"."=>"p")
        cutoff=E0+delta/alpha
        cutoff<target.info.window_cutoff || error("source cutoff exceeds saved guarded target")
        raw=measured(()->cached_window(cache,theta,cutoff;initial=24,maxstates=192),"solve_"*tag)
        s=measured(()->labelled(raw,scalar_space.observables.C2,at(scalar_space.family,theta)),"label_"*tag)
        audits[tag]=refinement_audit(s,scalar_space,theta;name=tag)
        open(joinpath(output,tag*".jls"),"w") do io
            serialize(io,(model="dqcp",N=8,theta,sector="scalar",E=s.E,V=s.V,C2=s.C2,
                C2_residuals=s.C2_residuals,residuals=s.residuals,absolute_residuals=s.info.absolute_residuals,
                window_cutoff=cutoff,guard_states=s.info.guard_states,solved_states=s.info.solved_states,
                delta_cut=delta,info=s.info))
        end
        r=measured(()->scalar_projection(candidates,s,target,stress,theta,"dqcp";raw_scale=baseline.raw_scale),"project_"*tag)
        d=describe_projection(s,r);d["delta_cut"]=delta
        d["additional_singlets_vs_baseline"]=length(r.scalars)-length(baseline.scalars)
        descriptions[tag]=d;windows[tag]=s;results[tag]=r
        open(joinpath(output,tag*"_projection.jls"),"w") do io
            serialize(io,(K=r.raw.K,K2=Matrix(r.raw.K2),source_singlet_indices=r.scalars,
                target_singlet_indices=r.vectors,projected_vectors=r.raw.lifted,
                projected_gaps=r.raw.projection.states.E,raw_scale=baseline.raw_scale,summary=d))
        end
        println((stage="window_result",delta,singlets=length(r.scalars),retained=d["retained_rank"],
                 K2=d["K2_eigenvalues"],ope=d["ope_projected"]));flush(stdout)
        tag
    end
    tags=[solve_source(6.0),solve_source(6.5)]
    if !any(descriptions[tag]["K2_nontrivial"] for tag in tags) ||
       descriptions[tags[2]]["singlet_dimension"]==descriptions[tags[1]]["singlet_dimension"]
        adaptive=min(7.0,target_cut_delta-0.1)
        adaptive>6.5+1e-8 && push!(tags,solve_source(adaptive))
    end
    comparisons=Dict{String,Any}()
    for i in 1:length(tags)-1
        a,b=tags[i:i+1];ra,rb=results[a],results[b]
        overlap=windows[a].V[:,ra.scalars]'*windows[b].V[:,rb.scalars]
        da,db=descriptions[a],descriptions[b]
        # Match higher projected singlets by their physical full-sector overlaps,
        # rather than by sorted-energy index across a changing retained rank.
        qa=apply(scalar_space.U,ra.raw.lifted);qb=apply(scalar_space.U,rb.raw.lifted)
        ia=setdiff(collect(axes(qa,2)),[da["matched_vacuum_index"],da["matched_singlet_index"]])
        ib=setdiff(collect(axes(qb,2)),[db["matched_vacuum_index"],db["matched_singlet_index"]])
        scored=sort([(fidelity=abs2(dot(qa[:,u],qb[:,v])),left=u,right=v) for u in ia for v in ib];by=x->-x.fidelity)
        used_a=Set{Int}();used_b=Set{Int}();level_matches=Dict{String,Any}[]
        for match in scored
            u,v=match.left,match.right
            u in used_a || v in used_b || begin
                push!(used_a,u);push!(used_b,v)
                push!(level_matches,Dict("left_index"=>u,"right_index"=>v,"fidelity"=>match.fidelity,
                    "identified"=>match.fidelity>0.5,"left_gap"=>da["projected_gaps"][u],
                    "right_gap"=>db["projected_gaps"][v],
                    "dimension_change"=>alpha*(db["projected_gaps"][v]-da["projected_gaps"][u])))
            end
        end
        comparisons[a*"_to_"*b]=Dict("new_singlets_added"=>db["singlet_dimension"]>da["singlet_dimension"],
            "singlets_added"=>db["singlet_dimension"]-da["singlet_dimension"],
            "ope_absolute_change"=>abs(db["ope_projected"]-da["ope_projected"]),
            "matched_singlet_gap_change"=>db["matched_projected_singlet_gap"]-da["matched_projected_singlet_gap"],
            "K2_difference_in_common_source_subspace"=>norm(ra.raw.K2-overlap*rb.raw.K2*overlap'),
            "source_subspace_singular_values"=>svdvals(overlap),
            "vacuum_fidelity_change"=>db["vacuum_fidelity"]-da["vacuum_fidelity"],
            "singlet_fidelity_change"=>db["singlet_fidelity"]-da["singlet_fidelity"],
            "higher_projected_level_matches"=>level_matches,
            "unmatched_higher_left"=>setdiff(ia,collect(used_a)),
            "unmatched_higher_right"=>setdiff(ib,collect(used_b)))
    end
    nontrivial=any(descriptions[tag]["K2_nontrivial"] for tag in tags)
    summary=Dict{String,Any}("model"=>"dqcp","N"=>8,"theta"=>theta,"created"=>string(now()),
        "baseline_output"=>baseline_output,"vacuum_energy"=>E0,"alpha"=>alpha,
        "raw_scale_real"=>real(baseline.raw_scale),"raw_scale_imag"=>imag(baseline.raw_scale),
        "baseline_ope_original"=>baseline_ope.value,"target_delta_cut"=>target_cut_delta,
        "target_states"=>length(target.E),"target_singlets"=>length(channel(target,0)),
        "target_guard_states"=>target.info.guard_states,"source_windows"=>descriptions,
        "comparisons"=>comparisons,"basis_and_residual_audits"=>audits,"timings"=>timings,
        "total_wall_seconds"=>time()-started,"julia_threads"=>Threads.nthreads(),
        "blas_threads"=>BLAS.get_num_threads(),"nontrivial_K2_observed"=>nontrivial,
        "stress_reuse"=>"Saved L2 stress spectrum and its recorded H/C2 residuals reused; L2 operator not rebuilt.",
        "normalization"=>"Baseline scalar/descendant calibration fixed, same theta and stress alpha; physical density-squared and pair-squared candidates built once.",
        "vacuum_S_OPE_limitation"=>"Vacuum and S lie below the first L1 singlet, so their strict-lowering columns vanish. Their unchanged projected OPE is forced by energy ordering and is not independent evidence of window precision. Nonzero higher-source K2, discarded ranks, and matched higher projected levels provide the nontrivial probe.",
        "scope"=>"Finite-N source-window probe. Saved guarded L1 target extends beyond every source cutoff; strict lowering makes higher targets inert. No coupling scan or claim of continuum convergence.")
    open(io->TOML.print(io,summary;sorted=true),joinpath(output,"summary.toml"),"w")
    open(io->serialize(io,cache.states[theta]),joinpath(output,"source_guard_spectrum.jls"),"w")
    nontrivial || error("no nonzero K2 found through the allowed source window; results saved for diagnosis")
    println((stage="complete",output,nontrivial_K2=true));summary
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 || error("usage: dqcp_n8_window_refine.jl BASELINE_OUT OUT")
    run_dqcp_window_refinement(ARGS[1],ARGS[2])
end
