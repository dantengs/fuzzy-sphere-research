#!/usr/bin/env julia

# Upper bound for energy-lowered K² on saved L2 source vectors.
# Uses *full* L'=1,2,3 CompSpaces: no target eigenspectrum is needed.
# Λ†Λ upper-bounds the energy-lowered K†K in each angular component.
# Usage: julia --project=PINNED_FUZZIFIED run_zhou_spin2_upper.jl N SPECTRUM SCALAR_KK SPIN2_PARTIAL OUTPUT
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

function load_source(root,a,b)
    key="s$(a)_s$(b)_L2"
    eigroot=joinpath(root,"blocks",key,"eig.ckpt")
    diagroot=joinpath(root,"blocks",key,"result_h.ckpt")
    eig=checked_checkpoint(eigroot);diag=checked_checkpoint(diagroot)
    eig.meta.run==diag.meta.run || error("Input identity mismatch $key")
    win=state_window(eig,diag)
    (win=win,dim=eig.dim,meta=eig.meta.run,
     sha=sha_file(joinpath(eigroot,"payload.jls")))
end

function one_component(root,out,seg,N,a,b,l,source,source_space,candidates,c,
                       generator_sha,partial_root)
    key="s$(a)_s$(b)_L2_full_L$(l)"
    path=joinpath(out,"components",key*".ckpt")
    target=BuildCompSpace([seg[a+1],seg[b+1]],[2N,0,0],2l)
    target.dim>0 || error("Empty full angular target $key")
    if isdir(path)
        saved=checked_checkpoint(path)
        saved.schema=="zhou-kk-spin2-full-image-v1" && saved.N==N &&
            saved.a==a && saved.b==b && saved.target_l==l &&
            saved.source_eig_sha==source.sha &&
            saved.generator_sha==generator_sha &&
            saved.target_dimension==target.dim ||
            error("Existing full-image component identity mismatch $key")
        println("RESUME FULL IMAGE $key")
        return saved
    end
    ops=(BuildCompOperator(source_space,target,candidates.density_squared,2),
         BuildCompOperator(source_space,target,candidates.symplectic_pair_squared,2))
    S=source.win
    Y=Matrix{Float64}(undef,target.dim,length(S.E))
    candidate_diag_gram=zeros(Float64,2,2,length(S.E))
    for j in eachindex(S.E)
        yd=ops[1]*S.V[:,j]
        yp=ops[2]*S.V[:,j]
        candidate_diag_gram[1,1,j]=dot(yd,yd)
        candidate_diag_gram[1,2,j]=candidate_diag_gram[2,1,j]=dot(yd,yp)
        candidate_diag_gram[2,2,j]=dot(yp,yp)
        Y[:,j]=c[1]*yd+c[2]*yp
    end
    gram=Y'*Y
    gram=Matrix(Symmetric((gram+gram')/2))
    minimum(eigvals(Symmetric(gram)))>=-1e-8 || error("Negative full-image Gram $key")
    if l in (1,2)
        old=checked_checkpoint(joinpath(partial_root,"components",
            "s$(a)_s$(b)_L2_to_L$(l).ckpt"))
        old.source_eig_sha==source.sha || error("Partial/full source mismatch $key")
        maximum(abs,candidate_diag_gram-old.image_gram)<1e-8 ||
            error("Full-image candidate norm disagrees with independent partial component $key")
    end
    value=(schema="zhou-kk-spin2-full-image-v1",N=N,a=a,b=b,target_l=l,
           target_dimension=target.dim,source_energy=copy(S.E),
           source_c2=[r.c2 for r in S.rows],source_eig_sha=source.sha,
           spectrum_meta=source.meta,generator_sha=generator_sha,
           calibrated_image_gram=gram,candidate_diag_gram=candidate_diag_gram)
    save_checkpoint(path,value)
    println("SAVED FULL IMAGE $key source=$(length(S.E)) target_dim=$(target.dim)")
    value
end

function analyze_pair(components,partial_channels)
    weights=(3/5,1.0,7/5)
    all(size(comp.calibrated_image_gram)==size(components[1].calibrated_image_gram)
        for comp in components) || error("Full-image source sizes differ")
    upper=sum(weights[i]*components[i].calibrated_image_gram for i in 1:3)
    upper=Matrix(Symmetric((upper+upper')/2))
    minimum(eigvals(Symmetric(upper)))>=-1e-8 || error("Negative complete Λ image Gram")
    results=NamedTuple[]
    for ch in partial_channels
        if ch.status!="partial_lower_bound_only"
            push!(results,(c2=ch.c2,status="partial_lower_window_unavailable",
                           result=nothing))
            continue
        end
        ids=ch.source_ids
        lower=ch.result.k2_partial_matrix
        block=upper[ids,ids]
        diff=Matrix(Symmetric((block-lower+block'-lower')/2))
        minimum(eigvals(Symmetric(diff)))>=-1e-8 ||
            error("Complete-image upper bound fails Loewner positivity C2=$(ch.c2)")
        lower_values=real.(eigvals(Symmetric(lower)))
        upper_values=real.(eigvals(Symmetric(block)))
        threshold=0.25
        n=length(ids)
        guaranteed_high=n-count(<=(threshold),lower_values)
        guaranteed_low=count(<=(threshold),upper_values)
        guaranteed_high+guaranteed_low<=n || error("Inconsistent threshold bracket")
        push!(results,(c2=ch.c2,status="rigorous_saved_source_bracket",
                       result=(source_count=n,lower_values=lower_values,
                               upper_values=upper_values,
                               minimum_upper_minus_lower_eigenvalue=minimum(eigvals(Symmetric(diff))),
                               guaranteed_high=guaranteed_high,
                               guaranteed_low=guaranteed_low,
                               undetermined=n-guaranteed_high-guaranteed_low)))
    end
    results
end

function main(args=ARGS)
    length(args)==5 || error("usage: run_zhou_spin2_upper.jl N SPECTRUM SCALAR_KK SPIN2_PARTIAL OUTPUT")
    N=parse(Int,args[1]);root=abspath(args[2]);scalar_root=abspath(args[3]);
    partial_root=abspath(args[4]);out=abspath(args[5])
    mkpath(out)
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    partial=checked_checkpoint(joinpath(partial_root,"summary.ckpt"))
    scalar.N==partial.N==N &&
        scalar.generator_coefficients==partial.generator_coefficients ||
        error("Scalar/partial calibration mismatch")
    c=scalar.generator_coefficients
    seg=checked_checkpoint(joinpath(root,"segment_spaces.ckpt")).spaces
    length(seg)==3 || error("Wrong segment checkpoint")
    generator_sha=sha_file(joinpath(@__DIR__,"ZhouGenerator.jl"))
    candidates=generator_candidates(N)
    all_pairs=[(a,b) for a in 0:2 for b in a:2]
    selected=if haskey(ENV,"KK_UPPER_PAIRS")
        [begin
             m=match(r"^(\d):(\d)$",strip(part))
             m===nothing && error("Invalid KK_UPPER_PAIRS entry: $part")
             (parse(Int,m[1]),parse(Int,m[2]))
         end for part in split(ENV["KK_UPPER_PAIRS"],",")]
    else
        all_pairs
    end
    all(p->p in all_pairs,selected) && length(unique(selected))==length(selected) ||
        error("Invalid or duplicate selected upper-bound pair")
    summaries=Dict{Tuple{Int,Int},Any}()
    for (a,b) in selected
        source=load_source(root,a,b)
        source_space=BuildCompSpace([seg[a+1],seg[b+1]],[2N,0,0],4)
        source_space.dim==source.dim || error("Source L2 basis changed")
        comps=ntuple(l->one_component(root,out,seg,N,a,b,l,
            source,source_space,candidates,c,generator_sha,partial_root),3)
        summaries[(a,b)]=analyze_pair(comps,partial.channels[(a,b)])
        GC.gc()
    end
    final=(schema="zhou-kk-spin2-bracket-v1",N=N,source_l=2,
           full_target_l=(1,2,3),weights=(3/5,1.0,7/5),
           lower_definition="saved lower-energy L1/L2 eigenstates only",
           upper_definition="all L1/L2/L3 CompSpace images of local Lambda, before energy projection",
           generator_coefficients=c,generator_sha=generator_sha,
           scalar_summary_sha=sha_file(joinpath(scalar_root,"summary.ckpt","payload.jls")),
           partial_summary_sha=sha_file(joinpath(partial_root,"summary.ckpt","payload.jls")),
           channels=summaries,
           caveat="operator bounds only within selected saved L2 source subspaces; exact old K2 needs L3 and target energy filtering")
    name=length(selected)==length(all_pairs) ? "summary.ckpt" :
        "summary_"*join(["s$(a)_s$(b)" for (a,b) in selected],"_")*".ckpt"
    save_checkpoint(joinpath(out,name),final)
    println("SAVED KK UPPER/LOWER BRACKET $(joinpath(out,name))")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
