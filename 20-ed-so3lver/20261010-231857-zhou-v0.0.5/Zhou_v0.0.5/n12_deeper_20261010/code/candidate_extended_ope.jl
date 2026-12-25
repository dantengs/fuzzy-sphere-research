# Full saved-window scalar KK and phi x phi tower; original checkpoints remain immutable.
using FuzzifiED,FuzzifiED.SO3lver,LinearAlgebra,Serialization,SHA,TOML
module Reference end
const OUT=Ref("")
const POLICY=Ref{Any}(nothing)
const REFCODE=Ref("")
sha(p)=open(io->bytes2hex(sha256(io)),p)
function cpu()
 if Sys.iswindows()
  a,b,c,d=(Ref{UInt64}(0) for _ in 1:4);h=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
  ccall((:GetProcessTimes,"kernel32"),Int32,(Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),h,a,b,c,d)!=0||error("CPU clock");return (c[]+d[])*1e-7
 end
 t=zeros(Int64,2);ccall(:clock_gettime,Cint,(Cint,Ptr{Int64}),2,t)==0||error("CPU clock");t[1]+t[2]*1e-9
end
function rss()
 Sys.islinux()||return -1
 m=match(r"(?m)^VmHWM:\s*(\d+)",read("/proc/self/status",String));m===nothing ? -1 : parse(Int,m[1])
end
function stage(f,label)
 t=time_ns();c=cpu();row=Dict{String,Any}("label"=>label,"status"=>"failed")
 println("BEGIN ",label);flush(stdout)
 try
  v=@timed f();wall=(time_ns()-t)*1e-9;used=cpu()-c
  merge!(row,Dict("status"=>"passed","wall_seconds"=>wall,"cpu_seconds"=>used,"busy_cores"=>used/wall,"allocated_bytes"=>v.bytes,"gc_seconds"=>v.gctime,"hwm_kib"=>rss()));return v.value
 catch e
  row["error"]=sprint(showerror,e);rethrow()
 finally
  open(joinpath(OUT[],"phases.toml"),"a") do io;TOML.print(io,Dict("phases"=>[row]);sorted=true);end
  println("END ",label," ",row["status"]);flush(stdout)
 end
end
buildpolicy()=(FuzzifiED.NumThreads=POLICY[].build_native;BLAS.set_num_threads(POLICY[].build_blas))
actionpolicy()=(FuzzifiED.NumThreads=POLICY[].action_threads;BLAS.set_num_threads(1))
function export_states(dir,side,w)
 Reference.csv(joinpath(dir,side*"_states.csv"),["index","original_index","energy","C2","state_key"],
  ((i,w.selected_indices[i],w.E[i],w.C2[i],"$(w.sha):$(w.selected_indices[i])") for i in eachindex(w.E)))
end
function export_edge(e)
 dir=joinpath(OUT[],"exports",e.name)
 for (p,M) in enumerate(e.overlaps);Reference.matrix_csv(joinpath(dir,"candidate$p.csv"),M);end
 Reference.csv(joinpath(dir,"image_gram.csv"),["source_index","candidate_p","candidate_q","value"],((j,p,q,e.image_gram[p,q,j]) for j in axes(e.image_gram,3) for p in axes(e.image_gram,1) for q in axes(e.image_gram,2)))
 export_states(dir,"source",e.source);export_states(dir,"target",e.target)
 Reference.toml(joinpath(dir,"identity.toml"),Dict("N"=>e.N,"g"=>e.g,"name"=>e.name,"source_L"=>e.li,"target_L"=>e.lf,"rank"=>e.rank,
  "source_sha"=>e.source.sha,"target_sha"=>e.target.sha,"source_diagnostic_sha"=>e.source.diagnostic_sha,"target_diagnostic_sha"=>e.target.diagnostic_sha,
  "source_selected_indices"=>e.source.selected_indices,"target_selected_indices"=>e.target.selected_indices,
  "source_dim"=>e.source.dim,"target_dim"=>e.target.dim,"source_count"=>length(e.source.E),"target_count"=>length(e.target.E),
  "source_max_h"=>e.source.max_h,"target_max_h"=>e.target.max_h,"source_max_c2"=>e.source.max_c2,"target_max_c2"=>e.target.max_c2,
  "source_terminal_gap"=>e.source.view_boundary_gap,"target_terminal_gap"=>e.target.view_boundary_gap,
  "source_complete"=>e.source.view_complete,"target_complete"=>e.target.view_complete,"script_sha"=>e.identity.script_sha,
  "generator_sha"=>e.identity.generator_sha,"source_run_sha"=>e.identity.source_run_sha,"reuse_payload_sha"=>e.reuse_sha,
  "source_scope"=>"full saved producer window, explicit immutable indices; no fixed first10 prefix"))
end
function reuse_edge(post,name,S,T,model,rank,nops)
 path=joinpath(post,"edges",name*".ckpt")
 isdir(path)||return nothing
 e=Reference.checked_checkpoint(path)
 e.N==model.nm&&e.g==model.g&&e.rank==rank&&e.source.sha==S.sha&&e.target.sha==T.sha||error("Old edge N/g/rank/full-wavefunction identity differs")
 e.source.diagnostic_sha==S.diagnostic_sha&&e.target.diagnostic_sha==T.diagnostic_sha||error("Old edge diagnostic producer differs")
 e.producer_runner_sha==model.runner_sha&&e.generator_sha==sha(joinpath(REFCODE[],"ZhouGenerator.jl"))||error("Old edge physical source changed")
 si=e.source.selected_indices;ti=e.target.selected_indices
 e.source.E==S.E[si]&&e.target.E==T.E[ti]&&e.source.C2==S.C2[si]&&e.target.C2==T.C2[ti]||error("Old edge state order/gauge mapping differs")
 length(e.overlaps)==nops&&all(size(M)==(length(ti),length(si)) for M in e.overlaps)||error("Old edge shape")
 (edge=e,source_ids=si,target_ids=ti,sha=sha(joinpath(path,"payload.jls")))
end
# Exact in-process sharing only: both directions use the identical ordered seg0 space.
const SHARED_KK_SEGMENTS=Ref{Any}(nothing)
function shared_kk_segments(segments,model)
 cached=SHARED_KK_SEGMENTS[]
 if cached!==nothing
  cached.space===segments[1]&&cached.N==model.nm&&cached.g==model.g||error("Shared SG key changed")
  return cached
 end
 terms=stage("shared_KK_terms_generation") do
  c=Reference.generator_candidates(model.nm);[c.density_squared,c.symplectic_pair_squared]
 end
 sg=[stage("shared_KK_BuildSegOperators_$p") do
  BuildSegOperators([segments[1],segments[1]],terms[p];num_th=POLICY[].build_native)
 end for p in eachindex(terms)]
 cached=(space=segments[1],N=model.nm,g=model.g,terms=terms,sg=sg)
 SHARED_KK_SEGMENTS[]=cached;cached
end
function compute_edge(root,post,segments,model,S,T,li,lf,rank,kind)
 name="$(kind)_L$(li)_L$(lf)";path=joinpath(OUT[],"edges",name*".ckpt")
 id=(N=model.nm,g=model.g,source_sha=S.sha,target_sha=T.sha,source_run_sha=sha(joinpath(root,"run.ckpt","payload.jls")),script_sha=sha(@__FILE__),reference_helper_sha=sha(joinpath(REFCODE[],"tuned_source_views.jl")),generator_sha=sha(joinpath(REFCODE[],"ZhouGenerator.jl")),li=li,lf=lf,rank=rank)
 if isdir(path)
  e=Reference.checked_checkpoint(path);e.identity==id||error("Existing extended edge belongs to changed inputs");export_edge(e);return e
 end
 buildpolicy()
 ss=BuildCompSpace([segments[1],segments[1]],[2model.nm,0,0],2li)
 ts=li==lf ? ss : BuildCompSpace([segments[1],segments[1]],[2model.nm,0,0],2lf)
 ss.dim==S.dim&&ts.dim==T.dim||error("Composite basis dimension changed")
 shared=nothing
 terms=if kind=="kk"
  shared=shared_kk_segments(segments,model);shared.terms
 else
  obs=AngModes(GetDensityObs(model.nm,2,Matrix{Int}(I,2,2);norm_r2=Float64(model.nm)));part=FilterL2(obs,rank);q=[0,0,0]
  [SingleSegCouple(2,1,part,2rank,q)-SingleSegCouple(2,2,part,2rank,q)]
 end
 ops=stage(name*"_operators") do
  [begin
    sg=kind=="kk" ? shared.sg[p] : BuildSegOperators([segments[1],segments[1]],t;num_th=POLICY[].build_native)
    op=BuildCompOperator(ss,ts,t,sg,2rank;disp_std=false,num_th=POLICY[].build_native)
    op.sgop===sg||error("Composite constructor did not retain shared SG")
    op
   end for (p,t) in enumerate(terms)]
 end
 M=[fill(NaN,length(T.E),length(S.E)) for _ in terms];G=fill(NaN,length(terms),length(terms),length(S.E))
 old=reuse_edge(post,name,S,T,model,rank,length(terms));reused=Int[]
 if old!==nothing
  for p in eachindex(M);M[p][old.target_ids,old.source_ids]=old.edge.overlaps[p];end
  G[:,:,old.source_ids]=old.edge.image_gram
  # KK old target was already the complete saved target; these are real full reused columns.
  old.target_ids==collect(eachindex(T.E))&&(reused=copy(old.source_ids))
 end
 compute=kind=="gamma2"&&li==lf&&old!==nothing ? setdiff(collect(eachindex(S.E)),old.source_ids) : setdiff(collect(eachindex(S.E)),reused)
 # Recompute vacuum/phi calibration columns as independent checks, without dropping the old data.
 checks=kind=="gamma2"&&li==lf ? [1,findfirst(c->abs(c-2)<1e-5,S.C2)] : [1]
 compute=sort(unique(vcat(compute,filter(!isnothing,checks))))
 actionpolicy()
 for j in compute
  v=S.V[:,j];images=stage(name*"_action_$j") do;[*(op,v;num_th=POLICY[].action_threads) for op in ops];end
  for p in eachindex(M)
   BLAS.set_num_threads(POLICY[].build_blas);column=T.V'*images[p];BLAS.set_num_threads(1)
   known=findall(isfinite,M[p][:,j]);!isempty(known)&&maximum(abs.(column[known]-M[p][known,j]))>1e-7&&error("Reused physical overlap failed direct-action check")
   M[p][:,j]=column
   for q in eachindex(M)
    value=dot(images[p],images[q]);isfinite(G[p,q,j])&&abs(value-G[p,q,j])>1e-7max(1.,abs(value))&&error("Reused image Gram changed")
    G[p,q,j]=value
   end
   if kind=="gamma2"&&li==lf
    for i in eachindex(S.E)
     isfinite(M[p][j,i])&&abs(M[p][j,i]-column[i])>1e-7&&error("Rank0 Hermiticity mismatch")
     M[p][j,i]=column[i]
    end
   end
  end
 end
 all(all(isfinite,m) for m in M)&&all(isfinite,G)||error("Unfilled extended matrix/Gram")
 for p in eachindex(M),j in eachindex(S.E)
  sum(abs2,M[p][:,j])<=G[p,p,j]+1e-7max(1.,G[p,p,j])||error("Capture exceeds full image norm")
 end
 if kind=="kk"
  off=[abs(a-b)>1e-5 for a in T.C2,b in S.C2]
  all(norm(m.*off)<=1e-6max(norm(m),1.) for m in M)||error("SO5-singlet generator changed C2")
 elseif li==lf
  norm(M[1]-M[1]')<=1e-7max(norm(M[1]),1.)||error("Rank0 Hermiticity")
 end
 e=(identity=id,name=name,N=model.nm,g=model.g,li=li,lf=lf,rank=rank,source=Reference.small(S),target=Reference.small(T),overlaps=M,image_gram=G,reuse_sha=old===nothing ? "none" : old.sha)
 Reference.save_checkpoint(path,e);export_edge(e);e
end
function scalar_projections(edge,coeff,threshold)
 S=edge.source;T=edge.target;tol=max(1e-8,10*(S.max_h+T.max_h));frontier=T.view_complete ? Inf : maximum(T.E)-tol
 states=Any[];channels=Any[]
 for cas in (0,2,5)
  allsrc=findall(c->abs(c-cas)<1e-5,S.C2);src=filter(i->S.E[i]<frontier,allsrc);ti=findall(c->abs(c-cas)<1e-5,T.C2)
  if isempty(src)
   push!(channels,(c2=cas,source_ids=src,excluded=setdiff(allsrc,src),status="no_guarded_source",result=nothing));continue
  end
  A=coeff[1]*edge.overlaps[1][ti,src]+coeff[2]*edge.overlaps[2][ti,src]
  K=A.*[T.E[t]<S.E[s]-tol for t in ti,s in src];K2=3*(K'*K)
  F=eigen(Hermitian((K2+K2')/2));minimum(F.values)>=-1e-8||error("Negative K2")
  keep=findall(<=(threshold),F.values);Q=F.vectors[:,keep];energies=Float64[];res=Float64[]
  if !isempty(keep)
   H=Diagonal(S.E[src]);D=eigen(Hermitian(Q'*H*Q));Q=Q*D.vectors;energies=D.values
   for j in axes(Q,2);Q[:,j].*=sign(Q[argmax(abs.(Q[:,j])),j]);end
   res=[norm(H*Q[:,j]-energies[j]*Q[:,j]) for j in eachindex(energies)]
   for j in eachindex(energies)
    v=zeros(length(S.E));v[src]=Q[:,j]
    push!(states,(c2=cas,energy=energies[j],residual=res[j],coeff=v,key="KK_t$(threshold)_C2_$(cas)_mode$j",k2=dot(Q[:,j],K2*Q[:,j])))
   end
  end
  result=(K2=K2,K=K,target_ids=ti,Q=Q,k2_values=F.values,energies=energies,residuals=res,frontier=frontier,lowering_tolerance=tol)
  push!(channels,(c2=cas,source_ids=src,excluded=setdiff(allsrc,src),status=isempty(keep) ? "no_low_K_mode" : "finite_window_KK_candidate_unassigned",result=result))
 end
 states=sort(states;by=s->s.energy)
 states,channels
end
function export_projection(states,channels,edge,threshold)
 base=joinpath(OUT[],"projections","threshold_$(threshold)")
 for ch in channels
  dir=joinpath(base,"C2_$(ch.c2)")
  Reference.toml(joinpath(dir,"identity.toml"),Dict("source_original_indices"=>ch.source_ids,"excluded_original_indices"=>ch.excluded,"status"=>ch.status,"C2"=>ch.c2,"threshold"=>threshold,"source_payload_sha256"=>edge.source.sha,"target_payload_sha256"=>edge.target.sha,"L0_to_L1_weight"=>3.0))
  ch.result===nothing&&continue;r=ch.result
  Reference.matrix_csv(joinpath(dir,"Q.csv"),r.Q);Reference.matrix_csv(joinpath(dir,"K2.csv"),r.K2);Reference.matrix_csv(joinpath(dir,"K_lower.csv"),r.K)
  Reference.csv(joinpath(dir,"k2_values.csv"),["mode","K2"],enumerate(r.k2_values))
  Reference.csv(joinpath(dir,"states.csv"),["mode","energy","energy_mixing_residual"],((j,r.energies[j],r.residuals[j]) for j in eachindex(r.energies)))
  Reference.toml(joinpath(dir,"guard.toml"),Dict("global_target_frontier"=>r.frontier,"lowering_energy_tolerance"=>r.lowering_tolerance,"target_original_indices"=>r.target_ids,"empty_C2_target_certified_only_by_global_frontier"=>isempty(r.target_ids)))
 end
 Q=isempty(states) ? zeros(length(edge.source.E),0) : hcat((s.coeff for s in states)...)
 Reference.matrix_csv(joinpath(base,"Q_full.csv"),Q)
 Reference.csv(joinpath(base,"states_full.csv"),["index","state_key","C2","energy","energy_mixing_residual","K2_expectation"],((i,s.key,s.c2,s.energy,s.residual,s.k2) for (i,s) in enumerate(states)))
end
function tower_rows(states,M,normalization,phi,context)
 rows=Any[]
 for s in states
  s.c2 in (0,5)||continue
  amp=dot(phi.coeff,M*s.coeff);factor=s.c2==0 ? 1. : sqrt(5)/2
  push!(rows,(context,s.key,s.c2,s.energy,s.residual,amp,abs(amp),normalization,factor,factor*abs(amp)/normalization,s.k2,
   "unassigned_scalar_energy_state; primary/descendant and physical parity require independent audit"))
 end
 rows
end
function raw_states(S)
 [(c2=round(Int,S.C2[i]),energy=S.E[i],residual=0.,coeff=Float64[j==i for j in eachindex(S.E)],key="$(S.sha):$i",k2=NaN) for i in eachindex(S.E)]
end
function contract(gamma,forward,reverse,coeff,cal,normref)
 S=gamma.source;M=gamma.overlaps[1];raw=raw_states(S);vac=first(filter(s->s.c2==0,raw));phi=first(filter(s->s.c2==2,raw))
 n=abs(dot(phi.coeff,M*vac.coeff));abs(n-normref)<=1e-8max(1.,normref)||error("Fresh raw normalization differs from completed run")
 allrows=tower_rows(raw,M,n,phi,"raw_full_saved")
 for threshold in (.05,.1,.25,.5)
  states,channels=scalar_projections(forward,coeff,threshold);export_projection(states,channels,forward,threshold)
  ps=filter(s->s.c2==2,states);vs=filter(s->s.c2==0,states)
  (isempty(ps)||isempty(vs))&&error("Projection lost phi/vacuum")
  pp=first(ps);vv=first(vs);pn=abs(dot(pp.coeff,M*vv.coeff));pn>1e-12||error("Projected normalization vanished")
  append!(allrows,tower_rows(states,M,pn,pp,"KK_threshold_$(threshold)"))
  Q=hcat((s.coeff for s in states)...);Reference.matrix_csv(joinpath(OUT[],"projections","threshold_$(threshold)","QGammaQ.csv"),Q'*M*Q)
  Reference.toml(joinpath(OUT[],"projections","threshold_$(threshold)","normalization.toml"),Dict("normalization"=>pn,"phi_state_key"=>pp.key,"vacuum_state_key"=>vv.key,"raw_normalization"=>n))
 end
 header=["context","state_key","C2","energy","energy_mixing_residual","signed_amplitude_stored_gauge","absolute_amplitude","normalization","factor","finite_N_magnitude","K2_expectation","identity_status"]
 Reference.csv(joinpath(OUT[],"phi_phi_scalar_tower.csv"),header,allrows)
 # Daughter links in BOTH directions, with energy-resolved strict lowering. Reverse branch alone is not full spin1 K2.
 links=Any[]
 for (direction,e,weight) in (("L0_to_L1",forward,3.),("L1_to_L0_branch_only",reverse,1/3))
  A=coeff[1]*e.overlaps[1]+coeff[2]*e.overlaps[2];tol=max(1e-8,10*(e.source.max_h+e.target.max_h))
  for s in eachindex(e.source.E),t in eachindex(e.target.E)
   abs(e.source.C2[s])<1e-5&&abs(e.target.C2[t])<1e-5||continue
   push!(links,(direction,s,t,e.source.E[s],e.target.E[t],A[t,s],weight*abs2(A[t,s]),e.target.E[t]<e.source.E[s]-tol))
  end
 end
 Reference.csv(joinpath(OUT[],"singlet_lowering_links.csv"),["direction","source_original_index","target_original_index","source_energy","target_energy","signed_amplitude","weighted_amplitude_squared","strictly_lowering"],links)
 (normalization=n,rows=allrows)
end
function rank2_tower(root,segments,model,S,post,phi_index)
 P=Reference;T=P.window(root,0,0,2,model;source=false);buildpolicy()
 ss=BuildCompSpace([segments[1],segments[1]],[2model.nm,0,0],0);ts=BuildCompSpace([segments[1],segments[1]],[2model.nm,0,0],4)
 obs=AngModes(GetDensityObs(model.nm,2,Matrix{Int}(I,2,2);norm_r2=Float64(model.nm)));part=FilterL2(obs,2);q=[0,0,0]
 terms=SingleSegCouple(2,1,part,4,q)-SingleSegCouple(2,2,part,4,q)
 op,back=stage("rank2_candidate_operators") do
  sg=BuildSegOperators([segments[1],segments[1]],terms;num_th=POLICY[].build_native)
  (BuildCompOperator(ss,ts,terms,sg,4;num_th=POLICY[].build_native),BuildCompOperator(ts,ss,terms,sg,4;num_th=POLICY[].build_native))
 end
 actionpolicy();image=stage("rank2_phi_action") do;*(op,S.V[:,phi_index];num_th=POLICY[].action_threads);end
 BLAS.set_num_threads(POLICY[].build_blas);amp=T.V'*image;BLAS.set_num_threads(1)
 sing=findall(c->abs(c)<1e-5,T.C2);reverse=Dict{Int,Float64}()
 for j in sing
  a=dot(S.V[:,phi_index],*(back,T.V[:,j];num_th=POLICY[].action_threads))/sqrt(5)
  abs(a-amp[j])<=1e-7||error("Rank2 signed reverse gate");reverse[j]=a
 end
 norm=TOML.parsefile(joinpath(post,"normalization.toml"))["density_normalization"]
 P.csv(joinpath(OUT[],"phi_phi_spin2_singlet_tower_raw.csv"),["target_original_index","state_key","energy","C2","signed_amplitude","reverse_div_sqrt5","normalization","factor","finite_N_magnitude","status"],
  ((j,"$(T.sha):$j",T.E[j],T.C2[j],amp[j],reverse[j],norm,sqrt(15/8),sqrt(15/8)*abs(amp[j])/norm,"raw_spin2_singlet; higher primary identity unresolved") for j in sing))
 P.csv(joinpath(OUT[],"rank2_phi_full_target_amplitudes.csv"),["target_original_index","energy","C2","amplitude"],((j,T.E[j],T.C2[j],amp[j]) for j in eachindex(T.E)))
 P.toml(joinpath(OUT[],"rank2_identity.toml"),Dict("source_sha"=>S.sha,"target_sha"=>T.sha,"phi_original_index"=>phi_index,"rank"=>2,"source_count"=>1,"target_count"=>length(T.E),"full_image_norm2"=>dot(image,image),"capture_norm2"=>sum(abs2,amp),"factor_evidence"=>"same rank2 singlet convention as validated Job3101 sqrt(15/8)","scope"=>"raw higher spin2 singlets only; no new spin2 primary projection or unsupported higher-irrep CG factor"))
end
function run(N,root,post,out,nth,ref)
 SHARED_KK_SEGMENTS[]=nothing
 P=Reference;OUT[]=out;REFCODE[]=ref;mkpath(out);POLICY[]=P.TunedSourceViews.thread_policy(N,nth)
 model=P.TunedSourceViews.validate_run(root,N)
 cal=TOML.parsefile(joinpath(post,"calibration.toml"));normdata=TOML.parsefile(joinpath(post,"normalization.toml"))
 cal["N"]==N&&cal["g"]==model.g&&normdata["N"]==N&&normdata["g"]==model.g&&normdata["radius_squared"]==N||error("Old completed normalization/calibration has wrong N/g")
 runsha=sha(joinpath(root,"run.ckpt","payload.jls"));normdata["source_run_sha"]==runsha&&cal["source_run_sha"]==runsha||error("Completed normalization/calibration from different source run")
 P.toml(joinpath(out,"derived_identity.toml"),Dict("N"=>N,"g"=>model.g,"source_run_sha"=>runsha,"calibration_sha"=>sha(joinpath(post,"calibration.toml")),"normalization_sha"=>sha(joinpath(post,"normalization.toml")),"script_sha"=>sha(@__FILE__)))
 coeff=Float64.(cal["coefficients"]);length(coeff)==2&&all(isfinite,coeff)||error("Calibration coefficients invalid")
 sg=stage("basis_load") do;P.TunedSourceViews.validate_basis(root,model);end
 resize!(sg.spaces,1);GC.gc()
 S=stage("full_L0_load") do;P.window(root,0,0,0,model;source=false);end
 T=stage("full_L1_load") do;P.window(root,0,0,1,model;source=false);end
 f=compute_edge(root,post,sg.spaces,model,S,T,0,1,1,"kk");GC.gc()
 b=compute_edge(root,post,sg.spaces,model,T,S,1,0,1,"kk");SHARED_KK_SEGMENTS[]=nothing;GC.gc()
 reverse_error=maximum(norm(b.overlaps[p]+sqrt(3)*f.overlaps[p]') for p in 1:2)
 reverse_error<=1e-7max(1.,maximum(norm,f.overlaps))||error("Full independently computed KK signed reverse relation failed")
 P.toml(joinpath(out,"kk_reverse_validation.toml"),Dict("error"=>reverse_error,"relation"=>"M_L1_to_L0 = -sqrt(3)*M_L0_to_L1'","full_saved_L0_count"=>length(S.E),"full_saved_L1_count"=>length(T.E)))
 T=nothing;GC.gc()
 gamma=compute_edge(root,post,sg.spaces,model,S,S,0,0,0,"gamma2")
 result=contract(gamma,f,b,coeff,cal,normdata["density_normalization"])
 P.toml(joinpath(out,"calibration.toml"),cal)
 if get(ENV,"EXT_OPE_RANK2","1")=="1"
  rank2_tower(root,sg.spaces,model,S,post,findfirst(c->abs(c-2)<1e-5,S.C2))
 end
 P.toml(joinpath(out,"summary.toml"),Dict("status"=>"extended_finite_N_matrices_and_unassigned_towers_complete","N"=>N,"g"=>model.g,
  "source_run_sha"=>runsha,"L0_payload_sha"=>S.sha,"L1_payload_sha"=>f.target.sha,"normalization_receipt_sha"=>sha(joinpath(post,"normalization.toml")),"calibration_receipt_sha"=>sha(joinpath(post,"calibration.toml")),
  "raw_normalization"=>result.normalization,"script_sha"=>sha(@__FILE__),"reference_script_sha"=>sha(joinpath(ref,"tuned_postprocess.jl")),"generator_sha"=>sha(joinpath(ref,"ZhouGenerator.jl")),
  "package_sha"=>model.package_sha,"producer_sha"=>model.runner_sha,"basis_sha"=>model.basis_origin.payload_sha,
  "n_raw_singlets"=>count(c->abs(c)<1e-5,S.C2),"n_nonvacuum_raw_singlets"=>count(c->abs(c)<1e-5,S.C2)-1,
  "interpretation"=>"No S-prime/S-double-prime assignment by energy ordering. Raw amplitudes include descendants and numerical zeros. Projection is a finite-window diagnostic; physical parity unresolved.",
  "high_L1_scope"=>"L1-to-L0 branch only for descendant chains; high L1 full K2 not certified without L2 coverage"))
 println("EXTENDED_OPE_COMPLETE ",out)
end
function main(args=ARGS)
 length(args)==5||error("usage: extended_ope.jl N SPECTRUM_ROOT OLD_FULL_POST OUTPUT THREADS")
 N=parse(Int,args[1]);root=abspath(args[2]);post=abspath(args[3]);out=abspath(args[4]);nth=parse(Int,args[5]);1<=nth<=Threads.nthreads()||error("Bad action workers")
 ref=abspath(get(ENV,"TUNED_REFERENCE_CODE",""));isfile(joinpath(ref,"tuned_postprocess.jl"))||error("Set TUNED_REFERENCE_CODE to immutable original code directory")
 for protected in (root,post,ref)
  rel=relpath(out,protected)
  (rel=="."||(!startswith(rel,"..")&&!isabspath(rel)))&&error("Output must be outside immutable inputs/reference")
 end
 Base.include(Reference,joinpath(ref,"tuned_postprocess.jl"));Base.invokelatest(run,N,root,post,out,nth,ref)
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
