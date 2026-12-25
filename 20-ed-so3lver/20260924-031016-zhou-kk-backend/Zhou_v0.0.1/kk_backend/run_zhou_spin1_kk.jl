#!/usr/bin/env julia

# Usage: julia --project=PINNED_FUZZIFIED run_zhou_spin1_kk.jl N SPECTRUM_CKPT SCALAR_KK_ROOT OUTPUT
# One immutable checkpoint per (sA,sB,L1→L') component, L'=0,1,2.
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
component_key(a,b,l)="s$(a)_s$(b)_L1_to_L$(l)"

function load_window(root,a,b,l)
    key=block_key(a,b,l)
    eigroot=joinpath(root,"blocks",key,"eig.ckpt")
    resultroot=joinpath(root,"blocks",key,"result_h.ckpt")
    eig=checked_checkpoint(eigroot)
    diag=checked_checkpoint(resultroot)
    eig.meta.run==diag.meta.run || error("Mismatched eigensystem/result identity $key")
    win=state_window(eig,diag)
    (window=win,dim=eig.dim,meta=eig.meta.run,
     eig_sha=sha_file(joinpath(eigroot,"payload.jls")),
     max_h=maximum(r.rh for r in diag.rows),
     max_c2=maximum(r.rc for r in diag.rows))
end

function one_component(root,output,seg,N,a,b,l,source,spaces,candidates,generator_sha,
                       scalar_root)
    key=component_key(a,b,l)
    path=joinpath(output,"components",key*".ckpt")
    target=load_window(root,a,b,l)
    source.meta==target.meta && source.meta.nm==N || error("Mixed spectrum identity $key")
    target_space=BuildCompSpace([seg[a+1],seg[b+1]],[2N,0,0],2l)
    target_space.dim==target.dim || error("SO3lver target basis dimension changed $key")
    if isdir(path)
        saved=checked_checkpoint(path)
        saved.schema=="zhou-kk-spin1-component-v1" && saved.N==N &&
            saved.a==a && saved.b==b && saved.target_l==l &&
            saved.generator_sha==generator_sha &&
            saved.source_eig_sha==source.eig_sha &&
            saved.target_eig_sha==target.eig_sha ||
            error("Existing spin-one component belongs to different source: $key")
        println("RESUME $key source=$(length(source.window.E)) target=$(length(target.window.E))")
        return saved
    end
    ops=(BuildCompOperator(spaces,target_space,candidates.density_squared,2),
         BuildCompOperator(spaces,target_space,candidates.symplectic_pair_squared,2))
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
    if l==0
        old=checked_checkpoint(joinpath(scalar_root,"pairs","s$(a)_s$(b).ckpt"))
        old.source_eig_sha==target.eig_sha && old.target_eig_sha==source.eig_sha ||
            error("Scalar pair and spin-one component use different eigenstates $key")
        for (new,back) in zip(overlaps,(old.overlap_density,old.overlap_pair))
            maximum(abs,new .+ sqrt(3).*back')<1e-8 ||
                error("L1→L0 reduced Hermitian relation failed $key")
        end
    elseif l==1
        for matrix in overlaps
            maximum(abs,matrix-matrix')<1e-8 ||
                error("L1→L1 reduced Hermiticity failed $key")
        end
    end
    value=(schema="zhou-kk-spin1-component-v1",N=N,a=a,b=b,target_l=l,
           generator_sha=generator_sha,spectrum_meta=source.meta,
           source_eig_sha=source.eig_sha,target_eig_sha=target.eig_sha,
           source_energy=copy(S.E),source_c2=[r.c2 for r in S.rows],
           target_energy=copy(T.E),target_c2=[r.c2 for r in T.rows],
           overlap_density=overlaps[1],overlap_pair=overlaps[2],
           image_gram=gram,
           source_max_h=source.max_h,source_max_c2=source.max_c2,
           target_max_h=target.max_h,target_max_c2=target.max_c2)
    save_checkpoint(path,value)
    println("SAVED $key source=$(length(S.E)) target=$(length(T.E))")
    value
end

function analyze_pair(components,coefficients;threshold=0.25)
    base=components[1]
    source_E=base.source_energy
    source_C2=base.source_c2
    labels=sort(unique(round.(Int,source_C2)))
    all(abs(source_C2[i]-round(source_C2[i]))<1e-5 for i in eachindex(source_C2)) ||
        error("Unresolved source Casimir eigenvalue")
    weights=(1/3,1.0,5/3)
    channels=NamedTuple[]
    for c2 in labels
        target_ids=[findall(i->abs(comp.target_c2[i]-c2)<1e-5,
                            eachindex(comp.target_c2)) for comp in components]
        missing=[l-1 for l in 1:3 if isempty(target_ids[l])]
        all_source=findall(i->abs(source_C2[i]-c2)<1e-5,eachindex(source_C2))
        if !isempty(missing)
            push!(channels,(c2=c2,status="missing_angular_or_C2_target",
                            source_count=length(all_source),missing_target_l=missing,
                            result=nothing))
            continue
        end
        ceiling=minimum(maximum(components[l].target_energy[target_ids[l]]) for l in 1:3)
        source_ids=filter(i->source_E[i]<ceiling-1e-8,all_source)
        if isempty(source_ids)
            push!(channels,(c2=c2,status="no_closed_source_energy_window",
                            source_count=length(all_source),missing_target_l=Int[],
                            target_ceiling=ceiling,result=nothing))
            continue
        end
        K2=zeros(Float64,length(source_ids),length(source_ids))
        captured_fraction=Float64[]
        missing_norm2_max=zeros(3)
        for l in 1:3
            comp=components[l]; ids=target_ids[l]
            M=coefficients[1]*comp.overlap_density[ids,source_ids]+
              coefficients[2]*comp.overlap_pair[ids,source_ids]
            K=M.*[comp.target_energy[t]<source_E[s]-1e-10 for t in ids,s in source_ids]
            K2 .+= weights[l]*(K'*K)
            for (col,j) in enumerate(source_ids)
                exact=real(dot(coefficients,comp.image_gram[:,:,j]*coefficients))
                captured=sum(abs2,M[:,col])
                captured<=exact+1e-8*max(1,exact) ||
                    error("Target overlap exceeds image norm for C2=$c2 L'=$(l-1)")
                exact>1e-14 && push!(captured_fraction,clamp(captured/exact,0,1))
                missing_norm2_max[l]=max(missing_norm2_max[l],max(exact-captured,0))
            end
        end
        F=eigen(Hermitian((K2+K2')/2))
        values=real.(F.values)
        count_low=count(<=(threshold),values)
        if count_low==0
            push!(channels,(c2=c2,status="no_mode_below_threshold",
                            source_count=length(source_ids),missing_target_l=Int[],
                            source_ids=source_ids,target_ceiling=ceiling,
                            result=(k2_values=values,
                                    target_capture_fraction_min=isempty(captured_fraction) ? nothing : minimum(captured_fraction),
                                    missing_window_norm2_max=missing_norm2_max)))
            continue
        end
        Q=F.vectors[:,1:count_low]
        H=Diagonal(source_E[source_ids])
        D=eigen(Hermitian(Q'*H*Q))
        V=Q*D.vectors
        residual=[norm(H*view(V,:,j)-D.values[j]*view(V,:,j)) for j in eachindex(D.values)]
        result=(k2_values=values,k2_matrix=Matrix(K2),
                projected_energies=D.values,projected_coefficients=V,
                energy_residuals=residual,kept_max=values[count_low],
                discarded_min=count_low<length(values) ? values[count_low+1] : Inf,
                target_ceiling=ceiling,closure_margin=ceiling-maximum(source_E[source_ids]),
                target_capture_fraction_min=isempty(captured_fraction) ? nothing : minimum(captured_fraction),
                target_capture_fraction_mean=isempty(captured_fraction) ? nothing :
                    sum(captured_fraction)/length(captured_fraction),
                missing_window_norm2_max=missing_norm2_max)
        push!(channels,(c2=c2,status="projected_three_target_saved_window_only",
                        source_count=length(source_ids),missing_target_l=Int[],
                        source_ids=source_ids,target_ceiling=ceiling,result=result))
    end
    channels
end

function main(args=ARGS)
    length(args)==4 || error("usage: run_zhou_spin1_kk.jl N SPECTRUM_CKPT SCALAR_KK_ROOT OUTPUT")
    N=parse(Int,args[1]);root=abspath(args[2]);scalar_root=abspath(args[3]);output=abspath(args[4])
    mkpath(output)
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    scalar.N==N && scalar.schema=="zhou-kk-summary-v1" || error("Wrong scalar KK calibration")
    coefficients=scalar.generator_coefficients
    segment=checked_checkpoint(joinpath(root,"segment_spaces.ckpt"))
    length(segment.spaces)==3 || error("Wrong segment checkpoint")
    generator_sha=sha_file(joinpath(@__DIR__,"ZhouGenerator.jl"))
    candidates=generator_candidates(N)
    summaries=Dict{Tuple{Int,Int},Any}()
    all_pairs=[(a,b) for a in 0:2 for b in a:2]
    selected=if haskey(ENV,"KK_SPIN1_PAIRS")
        [begin
             m=match(r"^(\d):(\d)$",strip(part))
             m===nothing && error("Invalid KK_SPIN1_PAIRS entry: $part")
             (parse(Int,m[1]),parse(Int,m[2]))
         end for part in split(ENV["KK_SPIN1_PAIRS"],",")]
    else
        all_pairs
    end
    all(p->p in all_pairs,selected) && length(unique(selected))==length(selected) ||
        error("KK_SPIN1_PAIRS contains duplicate or unsupported block")
    for (a,b) in selected
        source=load_window(root,a,b,1)
        space=BuildCompSpace([segment.spaces[a+1],segment.spaces[b+1]],[2N,0,0],2)
        space.dim==source.dim || error("SO3lver source basis dimension changed")
        comps=ntuple(l->one_component(root,output,segment.spaces,N,a,b,l-1,
                                      source,space,candidates,generator_sha,scalar_root),3)
        summaries[(a,b)]=analyze_pair(comps,coefficients)
        GC.gc()
    end
    final=(schema="zhou-kk-spin1-summary-v1",N=N,source_l=1,
           target_l=(0,1,2),weights=(1/3,1.0,5/3),
           generator_coefficients=coefficients,generator_sha=generator_sha,
           scalar_summary_sha=sha_file(joinpath(scalar_root,"summary.ckpt","payload.jls")),
           spectrum_root=root,channels=summaries,
           coverage="all three angular target components present as bases; finite saved eigenstate windows and missing C2 sectors reported per channel",
           excluded="L2 source needs L3 target; no L3 checkpoint")
    name=length(selected)==length(all_pairs) ? "summary.ckpt" :
        "summary_"*join(["s$(a)_s$(b)" for (a,b) in selected],"_")*".ckpt"
    save_checkpoint(joinpath(output,name),final)
    println("SAVED SPIN1 KK SUMMARY $(joinpath(output,name))")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
