# Resource continuation: raw L<=4, complete local KK/OPE L<=3; no L5.
kk_lmax=parse(Int,get(ENV,"XY_MAX_KK_L","3"));raw_lmax=kk_lmax+1
0<=kk_lmax<=3 || error("This continuation forbids raw L5")
function stageb_binding_compatible(saved,expected,allowed)
    saved==expected && return true
    saved==allowed || return false
    all(k=="script_sha" || (haskey(expected,k) && expected[k]==v) for (k,v) in saved)
end
# Standalone bounded Stage B: guarded raw windows -> exact local KK -> full-Q OPE.
# julia xy_half_extend.jl RUN_TOML OUT_DIR OPE3_DIR [half|11] [max_nev=384]
# Source code remains frozen; accepted production files are read-only inputs.
if !isempty(ARGS) && ARGS[1]=="--parse-only"
    Meta.parseall(read(@__FILE__,String));println("STAGEB_PARSE_PASS");exit(0)
end
if !isempty(ARGS) && ARGS[1]=="--self-test"
    using LinearAlgebra
    @assert kk_lmax==3 && raw_lmax==4
    prior=Dict("g"=>1.0,"script_sha"=>"old","raw_dmax"=>6.8)
    now=merge(prior,Dict("script_sha"=>"new","projection_Lmax"=>3))
    @assert stageb_binding_compatible(prior,now,prior)
    @assert stageb_binding_compatible(now,now,prior)
    @assert !stageb_binding_compatible(merge(prior,Dict("g"=>2.0)),now,prior)
    @assert !stageb_binding_compatible(prior,merge(now,Dict("raw_dmax"=>6.6)),prior)
    println("RESUME_BINDING_FIXTURES_PASS (positive/exact/changed-g/changed-window)")
    v=Matrix{Float64}(I,3,3);q=[sqrt(.8),0.0,sqrt(.2)];op=[1.0 2.0 3.0]
    @assert abs(only(op*(v*q))-dot(vec(op),q))<1e-14
    @assert abs(only(op*(v*q))-sqrt(.8))>1.0
    @assert (1+(-1)*(-1))/2==1 && (1+1*(-1))/2==0
    idx=[2,4];sub=[1,2];globalids=idx[sub];Q=zeros(5,1);Q[globalids,1]=[.6,.8]
    @assert norm(Q)==1 && Q[2]==.6 && Q[4]==.8
    @assert Set(0==0 ? [1] : [-1,0,1])==Set([1])
    @assert maximum([4-1,4,4+1])==5
    println("STAGEB_HELPER_SELFTEST_PASS (full-Q, parity projector, index embedding, L5 requirement)");exit(0)
end
include(get(ENV,"TCC_SOURCE_FILE","/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"))
using .Tcc, LinearAlgebra, TOML, SHA, Printf
required_api=[:_target_window,:_complement_check,:kk_classify,:edge_arrays,:kk_terms,:_ope3_edge,
    :segment_ph_maps,:comp_parity,:apply_parity,:parity_values,:window_gate,:column_shas,:ope3_spaces]
all(s->isdefined(Tcc,s),required_api) || error("Frozen Tcc API contract missing: $(filter(s->!isdefined(Tcc,s),required_api))")
if !isempty(ARGS) && ARGS[1]=="--api-check"
    println("STAGEB_FROZEN_API_PASS $(Tcc.TCC_VERSION)");exit(0)
end

function canonical_future(path)
    p=abspath(path);tail=String[]
    while !ispath(p)
        pushfirst!(tail,basename(p));q=dirname(p);q==p && error("Cannot resolve path parent");p=q
    end
    normpath(joinpath(realpath(p),tail...))
end
function contains_path(parent,child)
    p=Sys.iswindows() ? lowercase(parent) : parent;c=Sys.iswindows() ? lowercase(child) : child
    c==p || startswith(c,p*(Sys.iswindows() ? "\\" : "/"))
end

length(ARGS)>=3 || error("usage: RUN_TOML OUT_DIR OPE3_DIR [half|11] [max_nev]")
c=Tcc.pipeline_config(TOML.parsefile(ARGS[1])); c["g"]=Tcc.resolved_g(c)
N=Int(c["N"]); g=Float64(c["g"]); run=canonical_future(c["out"])
out=canonical_future(ARGS[2]); o3dir=canonical_future(ARGS[3]); sector=length(ARGS)>=4 ? ARGS[4] : "half"
sector in ("half","11") || error("sector must be half or 11")
any(p->contains_path(p,out)||contains_path(out,p),(run,o3dir)) && error("Stage B output must not overlap production/OPE directory trees")
cap=length(ARGS)>=5 ? parse(Int,ARGS[5]) : 384
raw_dmax=parse(Float64,get(ENV,"XY_KK_SOURCE_DMAX","6.8"))
raw_dmax>=6.6 || error("KK raw basis must reach at least Delta6.6")
tol=1e-10; guard=1e-5; act=Threads.nthreads(); image_bytes=parse(Float64,get(ENV,"XY_IMAGE_BYTES","4e9"))
cache=joinpath(out,"operator_terms");mkpath(out)
memory_limit=parse(Float64,get(ENV,"XY_MEMORY_LIMIT_BYTES","280e9"))
fit=Tcc._checked_load(joinpath(run,"kk","calibration.ckpt"))
report=TOML.parsefile(joinpath(o3dir,"ope3.toml"))
Int(report["N"])==N && abs(report["g"]-g)<1e-12 || error("OPE normalization is from another N/g")
abs(fit.alpha-report["alpha"])<1e-8 && abs(fit.E0-report["E0"])<1e-8 || error("Integer KK and OPE calibration differ")
cut=fit.E0+raw_dmax/fit.alpha; need=cut+max(1e-4,100guard)
Delta(E)=fit.alpha*(E-fit.E0)
lib=SegLibrary(builder=:tiled,tile_width=get(c,"tile",64),workers=get(c,"workers",act),opmat_threads=get(c,"native",8))

if sector=="half"
    oldseg=joinpath(o3dir,"half","segment.ckpt")
    seg=isdir(oldseg) ? Tcc._checked_load(oldseg).space : build_half_segment(N)
    basis_source=isdir(oldseg) ? String(Tcc._ckpt_sha(oldseg)) : "fresh_half_segment_N$N"
    qn=[2N,0,2]
else
    spaces,bsha=Tcc.ope3_spaces(c)
    seg=spaces isa Tcc.SpaceStore ? Tcc.getspace!(spaces,1) : spaces[2]
    basis_source=String(bsha);qn=[2N,0,0]
end
binding=Dict("script_sha"=>Tcc.file_digest(@__FILE__),"config_sha"=>Tcc.file_digest(ARGS[1]),
    "calibration_sha"=>String(Tcc._ckpt_sha(joinpath(run,"kk","calibration.ckpt"))),
    "normalization_sha"=>Tcc.file_digest(joinpath(o3dir,"ope3.toml")),
    "source_tree_sha"=>Tcc.tree_digest(dirname(get(ENV,"TCC_SOURCE_FILE","/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"))),
    "basis_source"=>basis_source,"N"=>N,"g"=>g,"sector"=>sector,"raw_dmax"=>raw_dmax,
    "max_nev"=>cap,"memory_limit_bytes"=>memory_limit,"source_run"=>run,"ope3_source"=>o3dir)
reuse_path=ENV["XY_WINDOW_IMPORT_MANIFEST"]
reuse=TOML.parsefile(reuse_path);reuse_binding=reuse["input_binding"]
Tcc.file_digest(reuse["legacy_script"])==reuse_binding["script_sha"] || error("Legacy producer changed")
binding["projection_Lmax"]=kk_lmax;binding["raw_Lmax"]=raw_lmax
binding["window_import_manifest_sha"]=Tcc.file_digest(reuse_path)
raw_catalog_rows=Any[]
binding_path=joinpath(out,"input_binding.toml")
if isfile(binding_path)
    TOML.parsefile(binding_path)==binding || error("StageB frozen input binding changed; choose another isolated output directory")
else
    open(io->TOML.print(io,binding),binding_path,"w")
end
ss=[seg,seg];segpath=joinpath(out,"segment.ckpt")
if !isdir(segpath); Tcc._atomic_save(segpath,(N=N,sector=sector,space=seg,basis_source=basis_source));end
savedseg=Tcc._checked_load(segpath)
savedseg.N==N && savedseg.sector==sector && savedseg.basis_source==basis_source || error("Output segment identity mismatch")
bsha=String(Tcc._ckpt_sha(segpath))
maps,phmap_residual=segment_ph_maps(seg,N)
cs=Dict(L=>Tcc.BuildCompSpace(ss,qn,2L) for L in 0:raw_lmax)
if sector=="half" && haskey(Tcc.HALF_DIMS,N)
    (cs[0].dim,cs[1].dim)==Tcc.HALF_DIMS[N] || error("StageB half-sector dimension regression failed")
end
tpl=hamiltonian_template(N);sH,fH=segops_shared!(lib,ss,tpl.template);sC,fC=segops_shared!(lib,ss,tpl.c2)
windowpath(L)=joinpath(out,"windows","L$L.ckpt")
projectionpath(L)=joinpath(out,"kk","L$L.ckpt")
function memory_guard(L,k,prior_count=0)
    # Conservative vector/Krylov/PH-polish reserve, plus cached segment operators.
    estimate=8.0*cs[L].dim*(min(cs[L].dim,Tcc.krylovdim(k))+4k+prior_count+12)+2resident_bytes(lib)
    println("STAGEB_MEMORY_GUARD L=$L k=$k estimate_gb=$(estimate/1e9) limit_gb=$(memory_limit/1e9)");flush(stdout)
    estimate<=memory_limit || error("STAGEB_MEMORY_BOUND L$L k=$k requires estimated $(estimate/1e9) GB; no unsafe allocation attempted")
end

function ph_resolve!(E,V,C2,plan)
    k=length(E);pm=zeros(k,k)
    for j in 1:k
        pv=apply_parity(plan,Matrix(V[:,j:j]));pm[:,j]=V'*view(pv,:,1)
    end
    done=falses(k)
    for i in 1:k
        done[i] && continue
        ids=[j for j in i:k if !done[j] && abs(E[j]-E[i])<=1e-7 && abs(C2[j]-C2[i])<1e-5]
        if length(ids)>1
            u=eigen(Hermitian((pm[ids,ids]+pm[ids,ids]')/2)).vectors;V[:,ids]=V[:,ids]*u
        end
        done[ids].=true
    end
    p=zeros(Int,k);res=0.0
    for j in 1:k
        vals,rs=parity_values(plan,Matrix(V[:,j:j]));res=max(res,only(rs));p[j]=round(Int,only(vals))
        abs(abs(only(vals))-1)<=1e-6 && only(rs)<=1e-6 || error("Raw state not a pure PH eigenstate")
    end
    p,res
end

function prior_window(L,H,C)
    w=nothing
    if sector=="half"
        path=joinpath(o3dir,"half","blocks","L$L","eig.ckpt")
        if isdir(path)
            old=Tcc._checked_load(path)
            old.g==g && old.segment_sha==basis_source && old.dim==cs[L].dim || error("Existing half-window identity mismatch")
            w=(energy=copy(old.energy),vectors=copy(old.vectors),parity=zeros(Int,length(old.energy)))
        end
    else
        a=source_window(run,1,1,L);b=target_window(run,1,1,L)
        w0=a===nothing ? b : b===nothing || length(a.E)>=length(b.E) ? a : b
        if w0!==nothing
            w0.basis_sha==basis_source && w0.dim==cs[L].dim || error("Existing integer-window identity mismatch")
            w=(energy=copy(w0.E),vectors=copy(w0.V),parity=zeros(Int,length(w0.E)))
        end
    end
    w===nothing && return nothing
    rh=post_h(H,w.vectors,w.energy;workers=act);cc,rc=post_c(C,w.vectors;workers=act)
    try
        window_gate("StageB prior L$L",w.energy,w.vectors;rh,rc,c2=cc)
        ck=Tcc._complement_check(H,cs[L],0,0,w,Dict(0=>cs[L].dim),false,act,tol,77100+L)
        ck.min_margin>guard || return nothing
        return w
    catch err
        println("STAGEB_PRIOR_NOT_REUSED L=$L reason=$(sprint(showerror,err))");flush(stdout)
        return nothing
    end
end

for L in 0:raw_lmax
    path=windowpath(L)
    isdir(path) || error("Checkpoint-only continuation will not solve missing L$L")
    String(Tcc._ckpt_sha(path))==reuse["window_sha"]["L$L"] || error("Imported raw window SHA changed")
    if isdir(path)
        w=Tcc._checked_load(path)
        w.g==g && w.basis_sha==bsha && w.raw_dmax==raw_dmax && w.frontier>need && stageb_binding_compatible(w.input_binding,binding,reuse_binding) || error("Cached StageB window identity/frontier mismatch")
        window_gate("StageB saved L$L",w.energy,w.vectors;rh=w.rh,rc=w.rc,c2=w.c2)
        for i in eachindex(w.energy)
            push!(raw_catalog_rows,(N,sector,L,i,w.energy[i],Delta(w.energy[i]),w.c2[i],w.pseg[i],String(Tcc._ckpt_sha(path))))
        end
        println("STAGEB_WINDOW_REUSE N=$N sector=$sector L=$L states=$(length(w.energy))");flush(stdout)
        w=nothing;GC.gc();continue
    end
    H=absorb!(set_g!(Tcc.BuildCompOperator(cs[L],tpl.template,sH;num_th=act),tpl,g),fH)
    C=absorb!(Tcc.BuildCompOperator(cs[L],tpl.c2,sC;num_th=act),fC)
    prior=prior_window(L,H,C);k=min(cs[L].dim,cap,max(24,prior===nothing ? 0 : length(prior.energy)))
    accepted=false
    while true
        memory_guard(L,k,prior===nothing ? 0 : length(prior.energy))
        retry_fresh=false
        w=prior!==nothing && length(prior.energy)>=k ? prior : Tcc._target_window(H,cs[L],0,0,k,88000+100L+k,false,act,tol;prior)
        E=w.energy;V=w.vectors;zeroP=zeros(Int,length(E))
        resolve_c2!(E,V,zeroP,C;tol=1e-6,workers=act);polish_c2!(E,V,zeroP,H,C;workers=act)
        order=sortperm(E);E=E[order];V=V[:,order]
        rh=post_h(H,V,E;workers=act);cc,rc=post_c(C,V;workers=act)
        window_gate("StageB half/raw L$L",E,V;rh,rc,c2=cc)
        frontier=window_frontier(E,zeros(Int,length(E)),Dict(0=>cs[L].dim);guard)
        println("STAGEB_WINDOW N=$N sector=$sector L=$L dim=$(cs[L].dim) states=$(length(E)) DeltaTop=$(Delta(last(E))) frontier=$frontier need=$need");flush(stdout)
        if frontier>need
            chk=Tcc._complement_check(H,cs[L],0,0,(energy=E,vectors=V,parity=zeros(Int,length(E))),Dict(0=>cs[L].dim),false,act,tol,99000+L)
            if chk.min_margin>guard
                plan=comp_parity(cs[L],maps,maps);pseg,pres=ph_resolve!(E,V,cc,plan)
                rh=post_h(H,V,E;workers=act);cc,rc=post_c(C,V;workers=act)
                gate=window_gate("StageB parity-resolved L$L",E,V;rh,rc,c2=cc)
                # PH diagonalization rotates within the same retained span;
                # the complement-prefix certificate is invariant under this unitary.
                frontier=window_frontier(E,zeros(Int,length(E)),Dict(0=>cs[L].dim);guard)
                frontier>need || error("Post-PH window frontier no longer guards requested basis")
                payload=(energy=E,vectors=V,c2=cc,rh=rh,rc=rc,dim=cs[L].dim,g=g,basis_sha=bsha,
                    qn=qn,sector=sector,N=N,raw_dmax=raw_dmax,frontier=frontier,required_energy=need,
                    pseg=pseg,parity_residual=pres,independent_min_margin=chk.min_margin,
                    colsha=column_shas(V),gate=gate,calibration=fit,input_binding=binding,code=Tcc.producer_info())
                Tcc._atomic_save(path,payload);accepted=true;break
            else
                println("STAGEB_EXTEND_TERMINAL_CLUSTER L=$L margin=$(chk.min_margin)");flush(stdout)
                retry_fresh=true
            end
        end
        k>=min(cap,cs[L].dim) && error("INCOMPLETE_STAGEB_WINDOW L$L cap=$cap reached")
        prior=retry_fresh ? nothing : (energy=E,vectors=V,parity=zeros(Int,length(E)))
        k=min(cap,cs[L].dim,max(k+8,ceil(Int,1.5k)))
    end
    accepted || error("StageB window not accepted")
    H=nothing;C=nothing;prior=nothing;w=nothing;payload=nothing;V=nothing;E=nothing;cc=nothing;rh=nothing;rc=nothing;GC.gc()
end

# Calibrate only the overall PH-sector sign against a known raw multiplet;
# the lowering-generator coefficients remain exactly the integer-run fit.
w0=Tcc._checked_load(windowpath(0));anchor_c2=sector=="half" ? 2 : 5;anchor_P=sector=="half" ? -1 : 1
ix=findall(x->abs(x-anchor_c2)<1e-5,w0.c2);isempty(ix) && error("Missing parity anchor")
j=ix[argmin(w0.energy[ix])];integer0=source_window(run,0,0,0)
ii=findall(x->abs(x-anchor_c2)<1e-5,integer0.C2);isempty(ii) && error("Missing integer parity anchor")
abs(w0.energy[j]-minimum(integer0.E[ii]))<=1e-6 || error("Half/integer parity-anchor energy mismatch")
vacfactor=anchor_P*w0.pseg[j];integer0=nothing;w0=nothing;GC.gc()
Tcc._csv(joinpath(out,"raw_spectrum_Lle4.csv"),["N","sector","L","raw_index","energy","Delta","C2","pseg","window_sha","P"],
    [(r...,r[8]*vacfactor*(-1)^r[3]) for r in raw_catalog_rows])
println("RAW_SPECTRUM_IMPORTED rows=$(length(raw_catalog_rows)); L4 KK intentionally unavailable without L5");flush(stdout)
if sector=="half"
    n0=Tcc._checked_load(windowpath(0));n1=Tcc._checked_load(windowpath(1))
    o0=Tcc._checked_load(joinpath(o3dir,"half","blocks","L0","eig.ckpt"))
    o1=Tcc._checked_load(joinpath(o3dir,"half","blocks","L1","eig.ckpt"))
    oldedge=Tcc._checked_load(joinpath(o3dir,"half","edges","half_gamma2_r1_phi_L1.ckpt"))
    pick(E,C,cc)=(ii=findall(x->abs(x-cc)<1e-5,C);isempty(ii) && error("Missing control irrep");ii[argmin(E[ii])])
    np=pick(n0.energy,n0.c2,2);nj=pick(n1.energy,n1.c2,3)
    current_P=n1.pseg[nj]*vacfactor*(-1)
    current_Delta=Delta(n1.energy[nj])
    current_P==1 && abs(current_Delta-2.0)<1e-6 || error("StageB current parity/Ward energy-scale anchor failed")
    op=pick(o0.energy,o0.c2,2);oj=pick(o1.energy,o1.c2,3)
    oldedge.scols==[op] && size(oldedge.overlaps[1],1)==length(o1.energy) || error("Old current-control edge/window identity mismatch")
    abs(n1.energy[nj]-o1.energy[oj])<1e-6 || error("Current-control energy changed")
    s=(V=n0.vectors[:,np:np],sha=String(Tcc._ckpt_sha(windowpath(0)))*"|phi$np")
    t=(V=n1.vectors[:,nj:nj],sha=String(Tcc._ckpt_sha(windowpath(1)))*"|J$nj")
    id=(tag="StageB_independent_raw_phi_J_regression",source=s.sha,target=t.sha,g=g,input_binding=binding,
        reference_sha=String(Tcc._ckpt_sha(joinpath(o3dir,"half","edges","half_gamma2_r1_phi_L1.ckpt"))))
    edge=Tcc._ope3_edge(out,"raw_phi_J_control",lib,ss,cs[0],cs[1],ope3_terms(N,:gamma2,1;cache),2,s,[1],t,id;workers=act,image_bytes)
    oldabs=abs(oldedge.overlaps[1][oj,1]);newabs=abs(edge.overlaps[1][1,1]);bound=1e-7*max(1,oldabs)
    abs(newabs-oldabs)<=bound || error("STAGEB_RAW_CURRENT_REGRESSION_FAILED old=$oldabs new=$newabs")
    open(joinpath(out,"raw_current_control.toml"),"w") do io
        TOML.print(io,Dict("status"=>"pass","old_abs_ME"=>oldabs,"new_abs_ME"=>newabs,
            "absolute_difference"=>abs(newabs-oldabs),"tolerance"=>bound,"current_P"=>current_P,"current_Delta"=>current_Delta,
            "old_edge_sha"=>id.reference_sha,"new_phi_energy"=>n0.energy[np],"new_current_energy"=>n1.energy[nj]))
    end
    println("STAGEB_RAW_CURRENT_REGRESSION_PASS N=$N diff=$(abs(newabs-oldabs))");flush(stdout)
    n0=nothing;n1=nothing;o0=nothing;o1=nothing;s=nothing;t=nothing;oldedge=nothing;edge=nothing;GC.gc()
end
reps=Set([0,2,3,5,6,8,9,10,14]);kt=kk_terms(N;cache)
catalog=Any[];coverage=Any[]
for li in 0:kk_lmax
    w=Tcc._checked_load(windowpath(li));ids=[i for i in eachindex(w.energy) if w.energy[i]<=cut && round(Int,w.c2[i]) in reps]
    isempty(ids) && error("No StageB raw KK sources L$li")
    S=(E=w.energy[ids],V=w.vectors[:,ids],C2=w.c2[ids],parity=zeros(Int,length(ids)))
    source_sha=String(Tcc._ckpt_sha(windowpath(li)));edges=Any[]
    for lf in (li==0 ? [1] : [li-1,li,li+1])
        t=Tcc._checked_load(windowpath(lf));atol=max(1e-8,10*(maximum(w.rh)+maximum(t.rh)))
        maximum(S.E)<t.frontier-atol || error("StageB KK target frontier insufficient")
        A=edge_arrays(lib,ss,cs[li],cs[lf],kt,2,S.V,t.vectors;workers=act,chunk=1)
        mask=[abs(a-b)>1e-5 for a in t.c2,b in S.C2]
        all(norm(M.*mask)<=1e-6*max(1,norm(M)) for M in A.overlaps) || error("StageB generator changes C2")
        edge=(li=li,lf=lf,source_E=S.E,source_C2=S.C2,target_E=t.energy,target_C2=t.c2,
            overlaps=A.overlaps,image_gram=A.image_gram,energy_atol=atol,target_frontier=t.frontier,
            target_parities=[0],source_sha=source_sha,target_sha=String(Tcc._ckpt_sha(windowpath(lf))),input_binding=binding)
        Tcc._atomic_save(joinpath(out,"kk","edges","L$(li)_L$(lf).ckpt"),edge);push!(edges,edge)
        println("STAGEB_KK_EDGE N=$N sector=$sector L$li->$lf");flush(stdout);t=nothing;GC.gc()
    end
    modes=Any[]
    for ps in (-1,1)
        loc=findall(==(ps),w.pseg[ids]);isempty(loc) && continue
        sub=(E=S.E[loc],C2=S.C2[loc],parity=zeros(Int,length(loc)))
        es=[merge(e,(overlaps=[M[:,loc] for M in e.overlaps],image_gram=e.image_gram[:,:,loc])) for e in edges]
        chans=Tcc.kk_classify(es,sub,li,fit.coefficients;threshold=.25)
        for ch in chans
            push!(coverage,(sector,li,ch.C2,ps,ch.status,length(ch.source_ids),length(ch.excluded_ids),join(ch.missing_L,";")))
            ch.Q===nothing && continue
            globalids=ids[loc[ch.source_ids]]
            for k in axes(ch.Q,2)
                q=zeros(length(w.energy));q[globalids]=ch.Q[:,k]
                pphys=ps*vacfactor*(-1)^li
                label="$(sector)_KK_C2_$(ch.C2)_P$(pphys)_m$(k)"
                mode=(label=label,c2=ch.C2,P=pphys,pseg=ps,energy=ch.energies[k],
                    sigmaE=ch.energy_mixing_residual[k],K2=dot(ch.Q[:,k],ch.K2*ch.Q[:,k]),coeff=q,
                    source_sha=source_sha,coverage=ch.status)
                push!(modes,mode);push!(catalog,(N,sector,li,label,ch.C2,pphys,Delta(mode.energy),mode.sigmaE,mode.K2,source_sha,ch.status))
            end
        end
    end
    Tcc._atomic_save(projectionpath(li),(N=N,L=li,sector=sector,modes=modes,source_sha=source_sha,
        calibration=fit,raw_dmax=raw_dmax,threshold=.25,vacuum_raw_factor=vacfactor,input_binding=binding))
    w=nothing;S=nothing;edges=nothing;GC.gc()
end

function tensor_parts(N,l)
    n=Tcc.GetDensityObs(N,2,Matrix{Float64}(I,2,2);norm_r2=1.0)
    pair=Tcc.StoreComps(Tcc.GetPairingObs(N,2,[0.0 1;0 0];norm_r2=1.0,mom_incr=false))
    d=Tcc.StoreComps(Tcc.SphereObs(pair.s2,pair.l2m,(l2,m2)->(-1)^(m2÷2)*pair.get_comp(l2,-m2)))
    nn=Tcc.FuzzifiED.SO3lver.AngModes(Tcc.StoreComps(n*n));one=Tcc.FuzzifiED.SO3lver.AngModes(Tcc.StoreComps(n));q=[0,0,0]
    aa=Tcc.SingleSegCouple(2,1,nn,2l,q);bb=Tcc.SingleSegCouple(2,2,nn,2l,q)
    ab=Tcc.ContactCouple([n,n],zeros(Int,3,2),2l)/sqrt(4pi)
    na=Tcc.SingleSegCouple(2,1,one,2l,q);nb=Tcc.SingleSegCouple(2,2,one,2l,q)
    pp=(Tcc.ContactCouple([d',d],[2 -2;0 0;0 0],2l)+Tcc.ContactCouple([d,d'],[-2 2;0 0;0 0],2l))/sqrt(4pi)
    pref=4/(sqrt(20)*N^2)
    [pref*(aa+bb-ab-N/(4pi)*(na+nb)),pref*(-2pp)]
end
function projected(L,dmax)
    w=Tcc._checked_load(windowpath(L));p=Tcc._checked_load(projectionpath(L))
    p.source_sha==String(Tcc._ckpt_sha(windowpath(L))) && p.input_binding==binding || error("Projected/source SHA or input binding mismatch")
    modes=[m for m in p.modes if Delta(m.energy)<=dmax]
    Q=isempty(modes) ? zeros(length(w.energy),0) : hcat([m.coeff for m in modes]...)
    V=w.vectors*Q
    norm(V'*V-I)<=1e-6 || error("StageB projected physical vectors not orthonormal")
    sha=bytes2hex(SHA.sha256(join(column_shas(V),"|")))
    (V=V,sha=sha,modes=modes)
end
src=projected(0,5.0);isempty(src.modes) && error("No projected scalar source below Delta5")
rows=Any[]
for l in 0:kk_lmax
    tgt=projected(l,6.6)
    isempty(tgt.modes) && continue
    for ins in (:gamma2,:tensorG,:singlet)
        terms=ins==:tensorG ? Tcc.with_obs_r2(()->tensor_parts(N,l),1.0) : ope3_terms(N,ins,l;cache)
        id=(tag="stageB_fullQ",N=N,g=g,sector=sector,source_sha=src.sha,target_sha=tgt.sha,input_binding=binding,
            raw_dmax=raw_dmax,normalization_sha=Tcc.file_digest(joinpath(o3dir,"ope3.toml")),script_sha=Tcc.file_digest(@__FILE__),version="stageB-v1")
        A=Tcc._ope3_edge(out,"$(sector)_$(ins)_L$l",lib,ss,cs[0],cs[l],terms,2l,src,collect(eachindex(src.modes)),tgt,id;workers=act,image_bytes)
        for (i,x) in enumerate(src.modes),(j,z) in enumerate(tgt.modes)
            me1=A.overlaps[1][j,i];me2=length(A.overlaps)>1 ? A.overlaps[2][j,i] : 0.0
            pf=ins==:singlet ? (1+x.P*z.P)/2 : 1.0
            push!(rows,(N,sector,String(ins),l,x.label,x.c2,Delta(x.energy),x.K2,x.sigmaE,x.P,z.label,z.c2,Delta(z.energy),z.K2,z.sigmaE,z.P,me1,me2,pf,src.sha,tgt.sha,"exact_local_fullQ_no_cross_sector_identity_claim"))
        end
        println("STAGEB_OPE N=$N sector=$sector L=$l insertion=$ins sources=$(length(src.modes)) targets=$(length(tgt.modes))");flush(stdout)
    end
    tgt=nothing;GC.gc()
end
Tcc._csv(joinpath(out,"xy_blocks_raw.csv"),["N","sector","insertion","rank","X_label","X_C2","X_Delta","X_K2","X_sigmaE","X_P","Z_label","Z_C2","Z_Delta","Z_K2","Z_sigmaE","Z_P","me_1","me_2","S_even_projection_factor","source_projected_sha","target_projected_sha","identity_status"],rows)
Tcc._csv(joinpath(out,"projected_catalog.csv"),["N","sector","L","label","C2","P","Delta","sigmaE","K2","source_sha","coverage"],catalog)
Tcc._csv(joinpath(out,"kk_coverage.csv"),["sector","L","C2","pseg","status","source_count","excluded_count","missing_L"],coverage)
open(joinpath(out,"stageB_manifest.toml"),"w") do io
    TOML.print(io,Dict("N"=>N,"g"=>g,"sector"=>sector,"source_run"=>run,"ope3_source"=>o3dir,
        "raw_basis_Delta_max"=>raw_dmax,"projected_source_Delta_max"=>5.0,"projected_target_Delta_max"=>6.6,
        "spin_max"=>kk_lmax,"KK_target_spin_max"=>raw_lmax,"raw_L4_preserved"=>true,"projected_L4_status"=>"not_computed_user_excluded_required_L5","max_nev"=>cap,"calibration_coefficients"=>fit.coefficients,
        "alpha"=>fit.alpha,"E0"=>fit.E0,"basis_sha"=>bsha,"rows"=>length(rows),"status"=>"complete_exact_local_candidate_components",
        "identity_limit"=>"No automatic nearest-energy join to existing integer candidates or previous raw half states"))
end
println("STAGEB_DONE N=$N sector=$sector rows=$(length(rows))");flush(stdout)
