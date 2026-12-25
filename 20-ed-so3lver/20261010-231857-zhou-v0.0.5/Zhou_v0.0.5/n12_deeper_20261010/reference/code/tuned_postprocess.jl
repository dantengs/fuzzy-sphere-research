#!/usr/bin/env julia
# Fixed-coupling checkpoint postprocessor. No eigensolver or coupling search.
# julia --project=FROZEN tuned_postprocess.jl N ROOT OUTPUT [THREADS] [L3_ROOT]
# N12 uses accepted g=1.0092383457693275. Explicit low-N smoke uses g=.95.
# POSTPROCESS_MODULE_DIR locates unmodified KKProjection.jl/ZhouGenerator.jl.
# POSTPROCESS_TARGET_ROOT supplies expanded targets, with primary-root fallback.
# Optional L3_ROOT must contain a full lowest-energy s0_s0_L3 window in the
# identical frozen basis/model, not a Casimir-filtered selection.

using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, SHA, TOML
const MODDIR = get(ENV,"POSTPROCESS_MODULE_DIR",@__DIR__)
include(joinpath(MODDIR,"KKProjection.jl"))
include(joinpath(MODDIR,"ZhouGenerator.jl"))
using .KKProjection, .ZhouGenerator
include(joinpath(@__DIR__,"tuned_source_views.jl"))
import .TunedSourceViews
const COMP_SHA = "93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
const SCHEMA = "tuned-g-kk-ope-source-view-v2"
sha(path) = open(io->bytes2hex(sha256(io)),path)
function package_sha(root)
    files=String[]
    for (dir,_,names) in walkdir(root)
        append!(files,(joinpath(dir,n) for n in names if endswith(n,".jl")))
    end
    sort!(files)
    bytes2hex(sha256(join((relpath(f,root)*":"*sha(f) for f in files),"\n")))
end
key(a,b,l) = "s$(a)_s$(b)_L$(l)"
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true

function puttext(path,body)
    if isfile(path)
        read(path,String)==body || error("Immutable export differs: $path")
        return
    end
    mkpath(dirname(path))
    tmp,io=mktemp(dirname(path))
    try
        write(io,body);close(io);mv(tmp,path)
    finally
        isopen(io) && close(io)
        isfile(tmp) && rm(tmp)
    end
end
function csv(path,header,rows)
    encode(x)="\""*replace(string(x),'"'=>"\"\"")*"\""
    io=IOBuffer();println(io,join(header,","))
    for row in rows; println(io,join(encode.(collect(row)),","));end
    puttext(path,String(take!(io)))
end
function toml(path,d)
    io=IOBuffer();TOML.print(io,d;sorted=true);puttext(path,String(take!(io)))
end
function matrix_csv(path,M)
    csv(path,["row","column","real","imag"],
        ((i,j,real(M[i,j]),imag(M[i,j])) for j in axes(M,2) for i in axes(M,1)))
end
compatible(a,b)=TunedSourceViews.physical_match(a,b)
window(root,a,b,l,model;source=false)=TunedSourceViews.load_window(root,a,b,l,model;source)
small(w)=TunedSourceViews.small_window(w)
function energy_atol(e)
    # Independently solved expanded targets can shift the SAME eigenvalue by
    # residual-size roundoff. Never classify these identity overlaps as lowering.
    sh=hasproperty(e.source,:max_h) ? e.source.max_h : 0.
    th=hasproperty(e.target,:max_h) ? e.target.max_h : 0.
    max(1e-8,10 * (sh+th))
end

function export_edge(output,e)
    dir=joinpath(output,"exports",e.name)
    for (i,M) in enumerate(e.overlaps);matrix_csv(joinpath(dir,"candidate$(i).csv"),M);end
    e.li==e.lf && matrix_csv(joinpath(dir,"basis_overlap.csv"),e.basis_overlap)
    csv(joinpath(dir,"image_gram.csv"),["source_index","candidate_p","candidate_q","value"],
        ((j,p,q,e.image_gram[p,q,j]) for j in axes(e.image_gram,3) for p in axes(e.image_gram,1) for q in axes(e.image_gram,2)))
    for (side,w) in (("source",e.source),("target",e.target))
        csv(joinpath(dir,side*"_states.csv"),["index","energy","C2"],
            ((i,w.E[i],w.C2[i]) for i in eachindex(w.E)))
        csv(joinpath(dir,side*"_full_states.csv"),["index","energy","C2"],((i,w.full_E[i],w.full_C2[i]) for i in eachindex(w.full_E)))
    end
    toml(joinpath(dir,"identity.toml"),merge(Dict("schema"=>SCHEMA,"name"=>e.name,
        "N"=>e.N,"g"=>e.g,"source_L"=>e.li,"target_L"=>e.lf,"rank"=>e.rank,
        "source_dim"=>e.source.dim,"target_dim"=>e.target.dim,"build_native"=>e.thread_policy.build_native,"build_blas"=>e.thread_policy.build_blas,"action_threads"=>e.thread_policy.action_threads,
        "source_sha"=>e.source.sha,"target_sha"=>e.target.sha,
        "source_diagnostic_sha"=>e.source.diagnostic_sha,"target_diagnostic_sha"=>e.target.diagnostic_sha,
        "generator_sha"=>e.generator_sha,"runner_sha"=>e.script_sha,"producer_runner_sha"=>e.producer_runner_sha,"source_run_sha"=>e.source_run_sha,"target_run_sha"=>e.target_run_sha,
        "source_max_h"=>e.source.max_h,"target_max_h"=>e.target.max_h,
        "source_terminal_gap"=>e.source.terminal_gap,"target_terminal_gap"=>e.target.terminal_gap,
        "strict_lowering_energy_atol"=>energy_atol(e),
        "source_max_c2"=>e.source.max_c2,"target_max_c2"=>e.target.max_c2,
        "image_gram_convention"=>"candidate-p by candidate-q for each individual source state; not cross-state Gram"),
        TunedSourceViews.view_fields("source",e.source),TunedSourceViews.view_fields("target",e.target)))
end

function edge(root,targetroot,output,segments,N,model,li,lf,rank,kind,nth)
    name="$(kind)_L$(li)_L$(lf)";path=joinpath(output,"edges",name*".ckpt")
    policy=TunedSourceViews.thread_policy(N,nth);BLAS.set_num_threads(policy.build_blas)
    # Hash checks on resume prevent silently reusing changed inputs.
    sourcepath=joinpath(root,"blocks",key(0,0,li),"eig.ckpt","payload.jls")
    targetpath=joinpath(targetroot,"blocks",key(0,0,lf),"eig.ckpt","payload.jls")
    gsha=sha(joinpath(MODDIR,"ZhouGenerator.jl"));rsha=sha(@__FILE__)
    if isdir(path)
        e=checked_checkpoint(path)
        e.schema==SCHEMA && e.N==N && e.g==model.g && e.li==li && e.lf==lf && e.rank==rank &&
        e.source.sha==sha(sourcepath) && e.target.sha==sha(targetpath) &&
        e.source.diagnostic_sha==sha(joinpath(dirname(dirname(sourcepath)),"result_h.ckpt","payload.jls")) &&
        e.target.diagnostic_sha==sha(joinpath(dirname(dirname(targetpath)),"result_h.ckpt","payload.jls")) &&
        e.generator_sha==gsha && e.script_sha==rsha && e.view_helper_sha==sha(joinpath(@__DIR__,"tuned_source_views.jl")) && e.thread_policy==policy || error("Changed edge identity: $name")
        export_edge(output,e);println("RESUME $name");flush(stdout);return e
    end
    S=window(root,0,0,li,model;source=true)
    target_is_source=kind!="kk"
    T=li==lf&&root==targetroot&&target_is_source ? S : window(targetroot,0,0,lf,model;source=target_is_source)
    ss=BuildCompSpace([segments[1],segments[1]],[2N,0,0],2li)
    ts=li==lf ? ss : BuildCompSpace([segments[1],segments[1]],[2N,0,0],2lf)
    ss.dim==S.dim && ts.dim==T.dim || error("Basis dimension mismatch for $name")
    terms=if kind=="kk"
        c=generator_candidates(N);[c.density_squared,c.symplectic_pair_squared]
    else
        n=AngModes(GetDensityObs(N,2,Matrix{Int}(I,2,2);norm_r2=Float64(N)))
        part=FilterL2(n,rank);q=[0,0,0]
        [SingleSegCouple(2,1,part,2rank,q)-SingleSegCouple(2,2,part,2rank,q)]
    end
    # These are reduced segment operators and matrix-free composite actions.
    # No D×D composite matrix is assembled; only two D-vectors coexist.
    FuzzifiED.NumThreads=policy.build_native
    ops=try
        [BuildCompOperator(ss,ts,t,BuildSegOperators([segments[1],segments[1]],t;num_th=policy.build_native),2rank;disp_std=false,num_th=policy.build_native) for t in terms]
    finally
        FuzzifiED.NumThreads=policy.action_threads
    end
    Ms=[zeros(length(T.E),length(S.E)) for _ in terms]
    G=zeros(length(terms),length(terms),length(S.E))
    println("EDGE $name sourceD=$(S.dim) targetD=$(T.dim) k=$(length(S.E)),$(length(T.E))");flush(stdout)
    for j in eachindex(S.E)
        images=[op*S.V[:,j] for op in ops]
        for p in eachindex(ops)
            Ms[p][:,j]=T.V'*images[p]
            for q in eachindex(ops);G[p,q,j]=dot(images[p],images[q]);end
            sum(abs2,Ms[p][:,j])<=G[p,p,j]+1e-7*max(1,G[p,p,j]) || error("Capture exceeds full image")
        end
        println("ACTION $name $j/$(length(S.E))");flush(stdout)
    end
    B=li==lf ? T.V'*S.V : zeros(0,0)
    if li==lf && S.view_sha==T.view_sha
        all(norm(M-M')<=1e-7*max(norm(M),1) for M in Ms) || error("Same-L Hermiticity failed")
    end
    if kind=="kk"
        off_c2=[abs(t-s)>1e-5 for t in T.C2,s in S.C2]
        all(norm(M.*off_c2)<=1e-6*max(norm(M),1) for M in Ms)||error("SO5-singlet generator changes Casimir")
    end
    e=(schema=SCHEMA,name=name,N=N,g=model.g,li=li,lf=lf,rank=rank,source=small(S),target=small(T),
       overlaps=Ms,image_gram=G,basis_overlap=B,generator_sha=gsha,script_sha=rsha,
       view_helper_sha=sha(joinpath(@__DIR__,"tuned_source_views.jl")),producer_runner_sha=model.runner_sha,
       source_run_sha=sha(joinpath(root,"run.ckpt","payload.jls")),target_run_sha=sha(joinpath(targetroot,"run.ckpt","payload.jls")),thread_policy=policy)
    save_checkpoint(path,e);export_edge(output,e);println("SAVED $name");flush(stdout);e
end

ids(w,c)=findall(i->abs(w.C2[i]-c)<1e-5,eachindex(w.E))
function reverse_check(forward,reverse,factor)
    if forward.source.sha!=reverse.target.sha || forward.target.sha!=reverse.source.sha
        return Dict("status"=>"ineligible_different_target_eigenbasis_payloads","factor"=>factor,
            "reason"=>"independent k40 target vectors may rephase/rotate; raw indices cannot equate their gauges")
    end
    ri=[findfirst(==(i),reverse.target.selected_indices) for i in forward.source.selected_indices]
    fi=[findfirst(==(i),forward.target.selected_indices) for i in reverse.source.selected_indices]
    all(!isnothing,ri)&&all(!isnothing,fi)||error("Common original-index conjugacy window missing")
    errors=[norm(reverse.overlaps[p][Int.(ri),:]+factor*forward.overlaps[p][Int.(fi),:]') for p in eachindex(forward.overlaps)]
    maximum(errors)<1e-7||error("Common-index reduced Hermitian conjugacy failed")
    Dict("status"=>"passed_common_original_indices","factor"=>factor,"errors"=>errors,
        "forward_target_rows"=>Int.(fi),"reverse_target_rows"=>Int.(ri))
end
function so5_types(c)
    # Exhaustive highest weights, including spinor types: lambda1>=lambda2>=0,
    # both integral or both half-integral. This identifies irrep TYPE, not copies.
    found=String[]
    for x in 0:(ceil(Int,2 * sqrt(2 * max(c,0)))+2)
        l1=x/2;l1*(l1+3)/2>c+1e-8 && continue
        for y in (x%2):2:x
            l2=y/2;abs((l1*(l1+3)+l2*(l2+1))/2-c)<1e-8 || continue
            a=(x-y)÷2;b=y;dim=(a+1)*(b+1)*(a+b+2)*(2a+b+3)÷6
            push!(found,"B2[$a;$b]_dim$(dim)")
        end
    end
    found
end
function calibrate(e,current)
    singlets=sort(ids(e.source,0);by=i->e.source.E[i]);length(singlets)>=2 || error("Need vacuum and S")
    v,s=singlets[1:2];js=ids(current,3);isempty(js)&&error("Need SO5 current candidate")
    j=js[argmin(current.E[js])];alpha=2/(current.E[j]-e.source.E[v]);alpha>0||error("Nonpositive scale")
    delta=alpha*(e.source.E[s]-e.source.E[v]);desc=ids(e.target,0);isempty(desc)&&error("Need scalar descendant calibration")
    predicted=e.source.E[s]+1/alpha;d=desc[argmin(abs.(e.target.E[desc].-predicted))]
    amps=[M[d,s] for M in e.overlaps];sgn=sign(amps[argmax(abs.(amps))]);sgn!=0||error("Zero calibration")
    F=eigen(Hermitian(e.image_gram[:,:,v]));factor=Diagonal(sqrt.(max.(F.values,0)))*F.vectors'
    fit=fit_vacuum_generator(factor,amps*sgn,sqrt(2delta))
    (coefficients=fit.coefficients,alpha=alpha,delta_s=delta,vacuum=v,singlet=s,descendant=d,current=j,
     vacuum_energy=e.source.E[v],current_energy=current.E[j],current_sha=current.sha,current_view_sha=current.view_sha,
     descendant_energy=e.target.E[d],descendant_gap_error=alpha*(e.target.E[d]-e.source.E[s])-1,
     calibration_error=fit.calibration_error,vacuum_leakage=fit.leakage,method=fit.method)
end

function classify(components,li,coeff;threshold=.25)
    base=components[1];S=base.source;required=li==0 ? [1] : [li-1,li,li+1]
    supplied=[e.lf for e in components];missing=setdiff(required,supplied)
    all(e.source.view_sha==S.view_sha for e in components)||error("Source views differ across angular components")
    # Full-window frontier, NOT max energy in each matched Casimir channel.
    ceiling=minimum(TunedSourceViews.coverage_frontier(e.target,energy_atol(e)) for e in components)
    channels=Any[]
    for c in sort(unique(round.(Int,S.C2)))
        allids=ids(S,c);src=filter(i->S.E[i]<ceiling-1e-8,allids)
        excluded=setdiff(allids,src)
        if !isempty(missing) || isempty(src)
            push!(channels,(c2=c,source_ids=src,excluded_ids=excluded,missing_l=missing,ceiling=ceiling,
                status=isempty(missing) ? "no_global_guarded_source" : "missing_angular_component",result=nothing));continue
        end
        K2=zeros(length(src),length(src));no_targets=Int[];leaks=Float64[]
        for e in components
            ti=ids(e.target,c);isempty(ti)&&push!(no_targets,e.lf)
            M=coeff[1]*e.overlaps[1][ti,src]+coeff[2]*e.overlaps[2][ti,src]
            lower=[e.target.E[t]<S.E[s]-energy_atol(e) for t in ti,s in src]
            K=M.*lower;weight=(2 * e.lf+1)/(2li+1)
            K2 .+= weight*(K'*K)
            for (col,s) in enumerate(src)
                full=dot(coeff,e.image_gram[:,:,s]*coeff);capt=sum(abs2,M[:,col])
                capt<=full+1e-7*max(1,full)||error("Calibrated capture exceeds image")
                push!(leaks,max(full-capt,0))
            end
        end
        F=eigen(Hermitian((K2+K2')/2));minimum(F.values)>=-1e-8||error("Negative K2")
        keep=findall(<=(threshold),F.values);Q=F.vectors[:,keep]
        Es=Float64[];res=Float64[]
        if !isempty(keep)
            H=Diagonal(S.E[src]);D=eigen(Hermitian(Q'*H*Q));Q=Q*D.vectors;Es=D.values
            # Fix reproducible real-vector phase by largest coordinate.
            for j in axes(Q,2);Q[:,j].*=sign(Q[argmax(abs.(Q[:,j])),j]);end
            res=[norm(H*Q[:,j]-Es[j]*Q[:,j]) for j in eachindex(Es)]
        end
        result=(K2=K2,k2_values=F.values,Q=Q,energies=Es,energy_residuals=res,
            no_matching_target_but_global_guard=no_targets,missing_full_image_norm2_max=maximum(leaks;init=0.),
            closure_margin=ceiling-maximum(S.E[src]))
        push!(channels,(c2=c,source_ids=src,excluded_ids=excluded,missing_l=missing,ceiling=ceiling,
            status=isempty(keep) ? "no_mode_below_threshold" : "finite_window_KK_candidates",result=result))
    end
    channels
end

function export_channels(output,li,channels,alpha,E0)
    records=Any[]
    for ch in channels
        dir=joinpath(output,"exports","projection_L$(li)_C2_$(ch.c2)")
        types=so5_types(ch.c2)
        toml(joinpath(dir,"status.toml"),Dict("source_L"=>li,"C2"=>ch.c2,"status"=>ch.status,
            "source_indices"=>ch.source_ids,"excluded_source_indices"=>ch.excluded_ids,
            "missing_target_L"=>ch.missing_l,"global_ceiling"=>ch.ceiling,
            "guard_assumption"=>"input eig is contiguous lowest-energy unfiltered block; strict global frontier",
            "SO5_irrep_types"=>types,"SO5_type_alias_status"=>(length(types)==1 ? "unique_Casimir_irrep_type" : "ambiguous_or_unknown"),
            "repeated_irrep_copies"=>"unresolved","physical_parity"=>"unresolved; segment exchange is not spacetime parity"))
        ch.result===nothing && continue
        r=ch.result;matrix_csv(joinpath(dir,"K2.csv"),r.K2);matrix_csv(joinpath(dir,"Q.csv"),r.Q)
        csv(joinpath(dir,"k2_values.csv"),["index","K2"],enumerate(r.k2_values))
        for j in eachindex(r.energies)
            push!(records,(li,ch.c2,j,r.energies[j],alpha*(r.energies[j]-E0),r.energy_residuals[j],
                r.closure_margin,join(ch.source_ids,";"),join(r.no_matching_target_but_global_guard,";"),join(types,"|"),ch.status))
        end
    end
    csv(joinpath(output,"kk_L$(li)_states.csv"),["L","C2","projected_index","energy","Delta_current_scaled",
        "energy_mixing_residual","global_guard_margin","source_indices","globally_guarded_empty_target_L","SO5_irrep_types","status"],records)
end

function mu_diagnostic(output,e,coeff)
    M=coeff[1]*e.overlaps[1]+coeff[2]*e.overlaps[2];L=e.li
    # A rotation-generator addition is diagonal in exact energy eigenstates.
    # Report mu in the SO3lver reduced convention J_red=sqrt(L(L+1)).
    rot=sqrt(L*(L+1));B=e.basis_overlap
    # B also carries independent signs/degenerate rotations of expanded target states.
    mu=dot(B,M)/max(sum(abs2,B),eps())/rot
    shifted=M-mu*rot*B
    mask=[e.target.E[t]<e.source.E[s]-energy_atol(e) for t in eachindex(e.target.E),s in eachindex(e.source.E)]
    err=norm((M-shifted).*mask)
    err<1e-5*max(norm(M),1)||error("Same-L overlap mixes distinct energies beyond residual tolerance")
    matrix_csv(joinpath(output,"exports","same_L$(L)_mu_subtracted.csv"),shifted)
    Dict("L"=>L,"fitted_mu_identity_component"=>mu,"nonlowering_residual_norm"=>norm(shifted.*(.!mask)),
        "lowering_shift_error"=>err,"status"=>"rotation_identity_ambiguity_diagnostic_only_not_unique_generator",
        "interpretation"=>"strictly lowering K2 excludes equal-energy matrix elements; mu cannot be fixed by scalar calibration")
end

function raw_basis(w)
    [(c2=round(Int,w.C2[i]),energy=w.E[i],residual=0.,coeff=Float64[j==i for j in eachindex(w.E)],label="raw_$(i)") for i in eachindex(w.E)]
end
function projected_basis(w,channels)
    states=Any[]
    for ch in channels
        ch.result===nothing && continue
        for j in eachindex(ch.result.energies)
            v=zeros(length(w.E));v[ch.source_ids]=ch.result.Q[:,j]
            push!(states,(c2=ch.c2,energy=ch.result.energies[j],residual=ch.result.energy_residuals[j],
                coeff=v,label="projected_C2_$(ch.c2)_$(j)"))
        end
    end
    sort(states;by=x->x.energy)
end
function anchors(output,label,s0,s2,e0,e2;target_status="raw_L2_primary_unverified")
    rows=Any[];status=Dict{String,Any}("evidence"=>label,"target_status"=>target_status)
    pick(states,c)=sort(filter(x->x.c2==c,states);by=x->x.energy)
    sing=pick(s0,0);phi=pick(s0,2);ten=pick(s0,5);stress=pick(s2,0)
    if isempty(sing)||isempty(phi)
        status["status"]="missing_vacuum_or_phi";toml(joinpath(output,"ope_$(label).toml"),status);return
    end
    v=sing[1];p=phi[1];M=e0.overlaps[1];A=e2.overlaps[1]
    normalization=abs(dot(p.coeff,M*v.coeff));normalization>1e-12||error("Vanishing phi normalization")
    status["normalization"]=normalization;status["vacuum"]=v.label;status["phi"]=p.label
    items=Any[]
    length(sing)>=2 ? push!(items,("phi_phi_S",sing[2],p,M,1.)) : (status["S"]="missing")
    !isempty(ten) ? push!(items,("phi_phi_T14",ten[1],p,M,sqrt(5)/2)) : (status["T14"]="missing")
    !isempty(stress) ? push!(items,("phi_phi_stress",p,stress[1],A,sqrt(15/8))) : (status["stress"]="missing")
    for (channel,src,tgt,op,factor) in items
        amp=dot(tgt.coeff,op*src.coeff)
        push!(rows,(label,channel,src.label,tgt.label,src.energy,tgt.energy,src.c2,tgt.c2,
            amp,normalization,factor,factor*abs(amp)/normalization,src.residual,tgt.residual,
            "finite_N_candidate_not_certified_CFT_OPE"))
    end
    # Export every Q_target' M Q_source, including coordinates for independent audit.
    Q0=hcat([s.coeff for s in s0]...)
    matrix_csv(joinpath(output,"exports","ope_$(label)_rank0.csv"),Q0'*M*Q0)
    matrix_csv(joinpath(output,"exports","ope_$(label)_Q0.csv"),Q0)
    if !isempty(s2)
        Q2=hcat([s.coeff for s in s2]...)
        matrix_csv(joinpath(output,"exports","ope_$(label)_rank2.csv"),Q2'*A*Q0)
        matrix_csv(joinpath(output,"exports","ope_$(label)_Q2.csv"),Q2)
    end
    for (L,states) in ((0,s0),(2,s2))
        csv(joinpath(output,"exports","ope_$(label)_basis_L$(L).csv"),["index","label","energy","C2","energy_mixing_residual"],
            ((i,s.label,s.energy,s.c2,s.residual) for (i,s) in enumerate(states)))
    end
    csv(joinpath(output,"ope_$(label).csv"),["evidence","channel","source_state","target_state","source_energy","target_energy",
        "source_C2","target_C2","signed_amplitude_arbitrary_state_phase","phi_normalization","factor","finite_N_estimate",
        "source_energy_mixing_residual","target_energy_mixing_residual","status"],rows)
    status["status"]="finite_N_candidate_not_certified_CFT_OPE"
    status["phase"]="real eigenvectors; absolute ratios invariant under independent signs; signed OPE gauge not certified"
    status["physical_parity"]="not measured; requires physical parity action, not bare segment exchange"
    status["full_SO5_alias"]="lowest C2 assignments only; other irreps/degenerate copies unresolved"
    toml(joinpath(output,"ope_$(label).toml"),status)
end

function main(args=ARGS)
    3<=length(args)<=5 || error("usage: tuned_postprocess.jl N ROOT OUTPUT [THREADS] [L3_ROOT]")
    N=parse(Int,args[1]);root=abspath(args[2]);output=abspath(args[3]);nth=length(args)>=4 ? parse(Int,args[4]) : Threads.nthreads()
    nth>=1||error("Threads must be positive");FuzzifiED.NumThreads=nth
    l3root=length(args)==5 ? abspath(args[5]) : get(ENV,"POSTPROCESS_L3_ROOT","")
    targetroot=get(ENV,"POSTPROCESS_TARGET_ROOT","")
    isempty(l3root) && !isempty(targetroot) && isdir(joinpath(targetroot,"blocks",key(0,0,3),"eig.ckpt")) && (l3root=targetroot)
    model=TunedSourceViews.validate_run(root,N)
    segments=TunedSourceViews.validate_basis(root,model)
    isempty(targetroot)&&(targetroot=root)
    isempty(l3root)&&isdir(joinpath(targetroot,"blocks",key(0,0,3),"eig.ckpt"))&&(l3root=targetroot)
    mkpath(output)
    for extra in unique(filter(!isempty,[l3root,targetroot]))
        compatible(checked_checkpoint(joinpath(extra,"run.ckpt")).meta,model)
        sha(joinpath(root,"segment_spaces.ckpt","payload.jls"))==sha(joinpath(extra,"segment_spaces.ckpt","payload.jls"))||error("Supplemental basis differs")
    end
    target_for(l)=!isempty(targetroot)&&isdir(joinpath(targetroot,"blocks",key(0,0,l),"eig.ckpt")) ? targetroot : root
    edges=Dict{Tuple{Int,Int},Any}()
    for (li,lf) in ((0,1),(1,0),(1,1),(1,2))
        edges[(li,lf)]=edge(root,target_for(lf),output,segments.spaces,N,model,li,lf,1,"kk",nth);GC.gc()
    end
    # Compare only rows/columns carrying the same original checkpoint indices.
    conjugacy=Dict("L0_L1"=>reverse_check(edges[(0,1)],edges[(1,0)],sqrt(3)))
    current=small(window(root,0,1,1,model;source=true));GC.gc()
    fit=calibrate(edges[(0,1)],current);coeff=fit.coefficients
    if N==12
        abs(fit.vacuum_energy-14.249922893434372)<1e-6&&abs(fit.current_energy-17.393037594566422)<1e-6||error("Tuned initial energy anchor mismatch")
    end
    views=Dict("s0_s0_L$(l)"=>TunedSourceViews.view_metadata(edges[(l,l==0 ? 1 : 0)].source) for l in 0:1)
    views["s0_s0_L2"]=TunedSourceViews.view_metadata(small(window(root,0,0,2,model;source=true)))
    views["s0_s1_L1"]=TunedSourceViews.view_metadata(current)
    toml(joinpath(output,"source_views.toml"),Dict("N"=>N,"g"=>model.g,"source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),
        "profile_sha256"=>sha(TunedSourceViews.profile_path()),"views"=>views,"source_count"=>sum(v["selected_count"] for v in values(views))))
    threshold=parse(Float64,get(ENV,"POSTPROCESS_K2_THRESHOLD","0.25"));threshold>=0||error("Bad K2 threshold")
    scalar=classify([edges[(0,1)]],0,coeff;threshold)
    vector=classify([edges[(1,l)] for l in 0:2],1,coeff;threshold)
    spin2=Any[]
    if !isempty(l3root)
        for lf in 1:3
            edges[(2,lf)]=edge(root,lf==3 ? l3root : target_for(lf),output,segments.spaces,N,model,2,lf,1,"kk",nth);GC.gc()
        end
        spin2=classify([edges[(2,l)] for l in 1:3],2,coeff;threshold)
        conjugacy["L1_L2"]=reverse_check(edges[(1,2)],edges[(2,1)],sqrt(5/3))
    end
    toml(joinpath(output,"reduced_conjugacy.toml"),conjugacy)
    for (li,ch) in ((0,scalar),(1,vector));export_channels(output,li,ch,fit.alpha,fit.vacuum_energy);end
    !isempty(spin2)&&export_channels(output,2,spin2,fit.alpha,fit.vacuum_energy)
    mu=mu_diagnostic(output,edges[(1,1)],coeff)
    toml(joinpath(output,"calibration.toml"),Dict("N"=>N,"g"=>model.g,"R2"=>N,"source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),"threshold"=>threshold,
        "coefficients"=>coeff,"alpha_current"=>fit.alpha,"vacuum_index"=>fit.vacuum,"singlet_index"=>fit.singlet,
        "descendant_index"=>fit.descendant,"current_index"=>fit.current,"current_sha"=>fit.current_sha,"current_view_sha"=>fit.current_view_sha,"current_indices"=>current.selected_indices,
        "vacuum_energy"=>fit.vacuum_energy,"current_energy"=>fit.current_energy,"delta_s"=>fit.delta_s,
        "descendant_energy"=>fit.descendant_energy,"descendant_gap_error"=>fit.descendant_gap_error,
        "fit_calibration_error"=>fit.calibration_error,"vacuum_leakage"=>fit.vacuum_leakage,"fit_method"=>fit.method,
        "same_L_mu_diagnostic"=>mu))
    e0=edge(root,root,output,segments.spaces,N,model,0,0,0,"gamma2",nth);GC.gc()
    e2=edge(root,root,output,segments.spaces,N,model,0,2,2,"gamma2",nth);GC.gc()
    raw0=raw_basis(e0.source);raw2=raw_basis(e2.target)
    if N==12
        profile=TOML.parsefile(TunedSourceViews.profile_path())["anchors"]
        for (label,w,c,rank) in (("phi",e0.source,2,1),("tensor",e0.source,5,1),("singlet",e0.source,0,2),("stress",e2.target,0,1))
            chosen=ids(w,c);length(chosen)>=rank||error("Missing tuned $label identity")
            abs(w.E[chosen[rank]]-profile[label])<1e-6||error("Tuned $label energy cross-check failed")
        end
    end
    anchors(output,"raw",raw0,raw2,e0,e2)
    v=ids(e0.source,0)[1];p=ids(e0.source,2)[1];ts=ids(e0.source,5)
    normdata=Dict{String,Any}("N"=>N,"g"=>model.g,"radius_squared"=>N,"R2"=>N,"source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),
        "density_normalization"=>abs(e0.overlaps[1][p,v]),"phi_energy"=>e0.source.E[p],
        "current_energy"=>fit.current_energy,"provenance"=>"fresh tuned-g raw eigenstates; Gamma2 rank0 R2=N; full source payload SHA and explicit selected indices bound",
        "source_sha"=>e0.source.sha,"target_sha"=>e0.target.sha,"source_indices"=>e0.source.selected_indices,"target_indices"=>e0.target.selected_indices,
        "vacuum_index"=>v,"phi_index"=>p,"normalization_status"=>"finite_N_raw_phi_anchor")
    !isempty(ts)&&(normdata["tensor_energy"]=e0.source.E[ts[1]])
    toml(joinpath(output,"normalization.toml"),normdata)
    pro0=projected_basis(e0.source,scalar)
    anchors(output,"projected_scalar_raw_spin2",pro0,raw2,e0,e2)
    !isempty(spin2)&&anchors(output,"projected_all",pro0,projected_basis(e2.target,spin2),e0,e2;target_status="finite_window_KK_projected_L2")
    final=(schema=SCHEMA,N=N,g=model.g,fit=fit,threshold=threshold,scalar=scalar,vector=vector,spin2=spin2)
    path=joinpath(output,"summary.ckpt")
    isdir(path) ? (checked_checkpoint(path)==final||error("Changed summary")) : save_checkpoint(path,final)
    toml(joinpath(output,"coverage.toml"),Dict("N"=>N,"g"=>model.g,"script_sha"=>sha(@__FILE__),
        "source_package_sha"=>model.package_sha,"comp_operator_sha"=>COMP_SHA,"source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),"profile_sha256"=>sha(TunedSourceViews.profile_path()),
        "L0_KK"=>"all allowed angular components; global saved-energy guards",
        "L1_KK"=>"L0 L1 L2; global saved-energy guards; mu diagnostic",
        "L2_KK"=>(isempty(l3root) ? "not evaluated: missing L3; no zero completion" : "L1 L2 L3; global saved-energy guards"),
        "phi_phi_J"=>"missing half-sector coverage; not computed",
        "other_SO5_groups"=>"not computed","full_SO5_alias"=>"unresolved",
        "s0_s1_KK"=>"not computed; original current used only as scale; supplemental L0/L2 do not imply KK completion",
        "physical_parity"=>"not measured; bare exchange cannot certify it",
        "CFT_certification"=>"none; fixed accepted finite-N gap-matching coupling; no continuum claim",
        "global_frontier_assumption"=>"all input windows contain contiguous lowest-energy eigenstates of full block",
        "raw_projected_separation"=>"separate files with explicit basis coefficient matrices",
        "memory"=>"one angular edge at a time; two candidate operators, source/target D-by-k eigenvectors and at most two D-vector images; no D-by-D composite matrix"))
    println("COMPLETE fixed-g KK/OPE at $output");flush(stdout)
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
