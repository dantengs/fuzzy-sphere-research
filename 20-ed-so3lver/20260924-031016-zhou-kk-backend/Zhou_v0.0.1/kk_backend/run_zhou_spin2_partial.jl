#!/usr/bin/env julia

# Finite-window lower bound only: L2→L1/L2 are saved, L2→L3 is absent.
# Usage: julia --project=PINNED_FUZZIFIED run_zhou_spin2_partial.jl N SPECTRUM_CKPT SCALAR_KK_ROOT SPIN1_ROOT OUTPUT
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using SHA
include(joinpath(@__DIR__,"KKProjection.jl"))
include(joinpath(@__DIR__,"ZhouGenerator.jl"))
using .KKProjection
using .ZhouGenerator
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
sha_file(path)=open(io->bytes2hex(sha256(io)),path)
block_key(a,b,l)="s$(a)_s$(b)_L$(l)"

function load_window(root,a,b,l)
    key=block_key(a,b,l)
    eigroot=joinpath(root,"blocks",key,"eig.ckpt")
    resultroot=joinpath(root,"blocks",key,"result_h.ckpt")
    eig=checked_checkpoint(eigroot);diag=checked_checkpoint(resultroot)
    eig.meta.run==diag.meta.run || error("Mixed eigensystem/result identity $key")
    win=state_window(eig,diag)
    (window=win,dim=eig.dim,meta=eig.meta.run,
     eig_sha=sha_file(joinpath(eigroot,"payload.jls")),
     max_h=maximum(r.rh for r in diag.rows),
     max_c2=maximum(r.rc for r in diag.rows))
end

function one_component(root,out,seg,N,a,b,l,source,source_space,candidates,
                       generator_sha,spin1_root)
    key="s$(a)_s$(b)_L2_to_L$(l)"
    path=joinpath(out,"components",key*".ckpt")
    target=load_window(root,a,b,l)
    target.meta==source.meta && target.meta.nm==N || error("Mixed spectrum input $key")
    target_space=BuildCompSpace([seg[a+1],seg[b+1]],[2N,0,0],2l)
    target_space.dim==target.dim || error("Target basis changed $key")
    if isdir(path)
        saved=checked_checkpoint(path)
        saved.schema=="zhou-kk-spin2-partial-component-v1" &&
            saved.N==N && saved.a==a && saved.b==b && saved.target_l==l &&
            saved.generator_sha==generator_sha &&
            saved.source_eig_sha==source.eig_sha &&
            saved.target_eig_sha==target.eig_sha ||
            error("Existing L2 component source mismatch $key")
        println("RESUME $key")
        return saved
    end
    ops=(BuildCompOperator(source_space,target_space,candidates.density_squared,2),
         BuildCompOperator(source_space,target_space,candidates.symplectic_pair_squared,2))
    S=source.window;T=target.window
    overlaps=[zeros(Float64,length(T.E),length(S.E)) for _ in 1:2]
    gram=zeros(Float64,2,2,length(S.E))
    for j in eachindex(S.E)
        images=(ops[1]*S.V[:,j],ops[2]*S.V[:,j])
        for p in 1:2
            overlaps[p][:,j]=T.V'*images[p]
            for q in p:2
                gram[p,q,j]=gram[q,p,j]=dot(images[p],images[q])
            end
        end
    end
    if l==1
        old=checked_checkpoint(joinpath(spin1_root,"components",
            "s$(a)_s$(b)_L1_to_L2.ckpt"))
        old.source_eig_sha==target.eig_sha && old.target_eig_sha==source.eig_sha ||
            error("Spin-one and spin-two components use different eigenstates $key")
        for (new,back) in zip(overlaps,(old.overlap_density,old.overlap_pair))
            maximum(abs,new .+ sqrt(5/3).*back')<1e-8 ||
                error("L2→L1 reduced Hermitian relation failed $key")
        end
    else
        for M in overlaps
            maximum(abs,M-M')<1e-8 || error("L2→L2 reduced Hermiticity failed $key")
        end
    end
    value=(schema="zhou-kk-spin2-partial-component-v1",N=N,a=a,b=b,target_l=l,
           generator_sha=generator_sha,spectrum_meta=source.meta,
           source_eig_sha=source.eig_sha,target_eig_sha=target.eig_sha,
           source_energy=copy(S.E),source_c2=[r.c2 for r in S.rows],
           target_energy=copy(T.E),target_c2=[r.c2 for r in T.rows],
           overlap_density=overlaps[1],overlap_pair=overlaps[2],image_gram=gram,
           source_max_h=source.max_h,source_max_c2=source.max_c2,
           target_max_h=target.max_h,target_max_c2=target.max_c2)
    save_checkpoint(path,value)
    println("SAVED $key source=$(length(S.E)) target=$(length(T.E))")
    value
end

function analyze_pair(components,c;threshold=0.25)
    base=components[1]
    source_E=base.source_energy;source_C2=base.source_c2
    all(abs(x-round(x))<1e-5 for x in source_C2) || error("Unresolved C2 label")
    labels=sort(unique(round.(Int,source_C2)))
    weights=(3/5,1.0)
    channels=NamedTuple[]
    for c2 in labels
        source_all=findall(i->abs(source_C2[i]-c2)<1e-5,eachindex(source_C2))
        target_ids=[findall(i->abs(comp.target_c2[i]-c2)<1e-5,
                            eachindex(comp.target_c2)) for comp in components]
        missing=[l for l in 1:2 if isempty(target_ids[l])]
        if !isempty(missing)
            push!(channels,(c2=c2,status="missing_saved_L1_or_L2_target",
                            source_count=length(source_all),missing_target_l=missing,
                            missing_L3=true,result=nothing))
            continue
        end
        ceiling=minimum(maximum(components[l].target_energy[target_ids[l]]) for l in 1:2)
        source=filter(i->source_E[i]<ceiling-1e-8,source_all)
        if isempty(source)
            push!(channels,(c2=c2,status="no_closed_saved_energy_window",
                            source_count=length(source_all),missing_target_l=Int[],
                            missing_L3=true,result=nothing))
            continue
        end
        K2=zeros(Float64,length(source),length(source))
        capture=Float64[];missing_norm2_max=zeros(2)
        for l in 1:2
            comp=components[l];ids=target_ids[l]
            M=c[1]*comp.overlap_density[ids,source]+c[2]*comp.overlap_pair[ids,source]
            K=M.*[comp.target_energy[t]<source_E[s]-1e-10 for t in ids,s in source]
            K2 .+= weights[l]*(K'*K)
            for (col,j) in enumerate(source)
                exact=real(dot(c,comp.image_gram[:,:,j]*c))
                captured=sum(abs2,M[:,col])
                captured<=exact+1e-8*max(1,exact) || error("Target projection exceeds image norm")
                exact>1e-14 && push!(capture,clamp(captured/exact,0,1))
                missing_norm2_max[l]=max(missing_norm2_max[l],max(exact-captured,0))
            end
        end
        F=eigen(Hermitian((K2+K2')/2))
        values=real.(F.values)
        count_low=count(<=(threshold),values)
        result=(k2_partial_values=values,k2_partial_matrix=Matrix(K2),
                mode_count_below_threshold=count_low,
                target_ceiling=ceiling,closure_margin=ceiling-maximum(source_E[source]),
                target_capture_fraction_min=isempty(capture) ? nothing : minimum(capture),
                missing_window_norm2_max=missing_norm2_max)
        push!(channels,(c2=c2,status="partial_lower_bound_only",
                        source_count=length(source),source_ids=source,
                        missing_target_l=Int[],missing_L3=true,result=result))
    end
    channels
end

function main(args=ARGS)
    length(args)==5 || error("usage: run_zhou_spin2_partial.jl N SPECTRUM SCALAR_KK SPIN1_KK OUTPUT")
    N=parse(Int,args[1]);root=abspath(args[2]);scalar_root=abspath(args[3]);
    spin1_root=abspath(args[4]);out=abspath(args[5])
    mkpath(out)
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    spin1=checked_checkpoint(joinpath(spin1_root,"summary.ckpt"))
    scalar.N==spin1.N==N &&
        scalar.generator_coefficients==spin1.generator_coefficients ||
        error("Calibration mismatch between scalar and spin-one KK")
    c=scalar.generator_coefficients
    seg=checked_checkpoint(joinpath(root,"segment_spaces.ckpt")).spaces
    length(seg)==3 || error("Wrong segment checkpoint")
    generator_sha=sha_file(joinpath(@__DIR__,"ZhouGenerator.jl"))
    candidates=generator_candidates(N)
    summaries=Dict{Tuple{Int,Int},Any}()
    all_pairs=[(a,b) for a in 0:2 for b in a:2]
    selected=if haskey(ENV,"KK_SPIN2_PAIRS")
        [begin
             m=match(r"^(\d):(\d)$",strip(part))
             m===nothing && error("Invalid KK_SPIN2_PAIRS entry: $part")
             (parse(Int,m[1]),parse(Int,m[2]))
         end for part in split(ENV["KK_SPIN2_PAIRS"],",")]
    else
        all_pairs
    end
    all(p->p in all_pairs,selected) && length(unique(selected))==length(selected) ||
        error("Invalid or duplicate selected L2 pair")
    for (a,b) in selected
        source=load_window(root,a,b,2)
        source_space=BuildCompSpace([seg[a+1],seg[b+1]],[2N,0,0],4)
        source_space.dim==source.dim || error("Source basis changed")
        components=ntuple(l->one_component(root,out,seg,N,a,b,l,
            source,source_space,candidates,generator_sha,spin1_root),2)
        summaries[(a,b)]=analyze_pair(components,c)
        GC.gc()
    end
    final=(schema="zhou-kk-spin2-partial-summary-v1",N=N,source_l=2,
           available_target_l=(1,2),missing_target_l=3,
           weights_available=(3/5,1.0),missing_weight=7/5,
           lower_bound=true,generator_coefficients=c,generator_sha=generator_sha,
           scalar_summary_sha=sha_file(joinpath(scalar_root,"summary.ckpt","payload.jls")),
           spin1_summary_sha=sha_file(joinpath(spin1_root,"summary.ckpt","payload.jls")),
           channels=summaries,
           interpretation="Loewner lower bound only; absent L3 term is PSD and low partial K² does not certify a primary")
    name=length(selected)==length(all_pairs) ? "summary.ckpt" :
        "summary_"*join(["s$(a)_s$(b)" for (a,b) in selected],"_")*".ckpt"
    save_checkpoint(joinpath(out,name),final)
    println("SAVED L2 PARTIAL SUMMARY $(joinpath(out,name))")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
