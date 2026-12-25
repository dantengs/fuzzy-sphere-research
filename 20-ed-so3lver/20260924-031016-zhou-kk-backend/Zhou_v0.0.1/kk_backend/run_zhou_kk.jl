#!/usr/bin/env julia

# Usage: julia --project=PINNED_FUZZIFIED run_zhou_kk.jl N SPECTRUM_CKPT KK_OUTPUT
# Processes one (sA,sB,L=0→1) pair at a time and writes immutable checkpoints.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
include(joinpath(@__DIR__, "KKProjection.jl"))
include(joinpath(@__DIR__, "ZhouGenerator.jl"))
using .KKProjection
using .ZhouGenerator

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true

function pair_data(root, seg, N, a, b, outroot)
    key = "s$(a)_s$(b)"
    out = joinpath(outroot, "pairs", key * ".ckpt")
    generator_sha = open(io->bytes2hex(sha256(io)),joinpath(@__DIR__,"ZhouGenerator.jl"))
    source_file=joinpath(root,"blocks",key*"_L0","eig.ckpt","payload.jls")
    target_file=joinpath(root,"blocks",key*"_L1","eig.ckpt","payload.jls")
    source_sha=open(io->bytes2hex(sha256(io)),source_file)
    target_sha=open(io->bytes2hex(sha256(io)),target_file)
    if isdir(out)
        saved=checked_checkpoint(out)
        saved.schema=="zhou-kk-pair-v1" && saved.N==N && saved.key==key &&
            saved.generator_sha==generator_sha && saved.source_eig_sha==source_sha &&
            saved.target_eig_sha==target_sha ||
            error("Existing KK pair has different source identity")
        return saved
    end
    source_eig = checked_checkpoint(joinpath(root,"blocks",key*"_L0","eig.ckpt"))
    target_eig = checked_checkpoint(joinpath(root,"blocks",key*"_L1","eig.ckpt"))
    source_result = checked_checkpoint(joinpath(root,"blocks",key*"_L0","result_h.ckpt"))
    target_result = checked_checkpoint(joinpath(root,"blocks",key*"_L1","result_h.ckpt"))
    source_eig.meta.run == target_eig.meta.run == source_result.meta.run == target_result.meta.run ||
        error("Mixed spectrum run identities for $key")
    source_eig.meta.run.nm == N || error("Checkpoint N does not match requested N")
    S = state_window(source_eig, source_result)
    T = state_window(target_eig, target_result)
    sec_tot = [2N,0,0]
    space0 = BuildCompSpace([seg[a+1],seg[b+1]], sec_tot, 0)
    space1 = BuildCompSpace([seg[a+1],seg[b+1]], sec_tot, 2)
    space0.dim == source_eig.dim && space1.dim == target_eig.dim ||
        error("SO3lver basis/checkpoint mismatch for $key")
    c = generator_candidates(N)
    operators = (BuildCompOperator(space0,space1,c.density_squared,2),
                 BuildCompOperator(space0,space1,c.symplectic_pair_squared,2))
    overlaps = [zeros(Float64,length(T.E),length(S.E)) for _ in 1:2]
    gram = zeros(Float64,2,2,length(S.E))
    for j in eachindex(S.E)
        images = (operators[1] * S.V[:,j],operators[2] * S.V[:,j])
        for p in 1:2
            overlaps[p][:,j] = T.V' * images[p]
            for q in p:2
                gram[p,q,j] = gram[q,p,j] = dot(images[p],images[q])
            end
        end
    end
    value = (schema="zhou-kk-pair-v1", N=N, key=key, a=a, b=b,
             generator_sha=generator_sha,
             spectrum_meta=source_eig.meta.run,
             source_energy=S.E, target_energy=T.E,
             source_c2=[r.c2 for r in S.rows], target_c2=[r.c2 for r in T.rows],
             overlap_density=overlaps[1], overlap_pair=overlaps[2],
             image_gram=gram,
             source_eig_sha=source_sha,target_eig_sha=target_sha)
    save_checkpoint(out,value)
    println("SAVED KK pair $key source=$(length(S.E)) target=$(length(T.E))")
    value
end

function c2_groups(values; tol=1e-5)
    labels = [round(Int,v) for v in values]
    all(i -> abs(values[i]-labels[i]) <= tol, eachindex(values)) ||
        error("Casimir value cannot be assigned within tolerance")
    sort(unique(labels))
end

function choose_fit(pairs)
    p=pairs[(0,0)]
    src=findall(i -> abs(p.source_c2[i])<1e-5, eachindex(p.source_c2))
    tgt=findall(i -> abs(p.target_c2[i])<1e-5, eachindex(p.target_c2))
    length(src)>=2 && !isempty(tgt) || error("Missing singlet calibration states")
    sort!(src;by=i->p.source_energy[i])
    vacuum,singlet=src[1:2]
    q=pairs[(0,1)]
    currents=findall(i -> abs(q.target_c2[i]-3)<1e-5, eachindex(q.target_c2))
    isempty(currents) && error("Missing SO(5) current to set energy scale")
    E0=p.source_energy[vacuum]
    EJ=minimum(q.target_energy[currents])
    alpha=2/(EJ-E0)
    delta_s=alpha*(p.source_energy[singlet]-E0)
    predicted=p.source_energy[singlet]+1/alpha
    descendant=tgt[argmin(abs.(p.target_energy[tgt].-predicted))]
    amps=[p.overlap_density[descendant,singlet],p.overlap_pair[descendant,singlet]]
    signphase=sign(amps[argmax(abs.(amps))]); signphase==0 && error("Zero calibration amplitudes")
    G=p.image_gram[:,:,vacuum]
    F=eigen(Hermitian(G))
    calibration=Float64.(amps).*signphase
    # The old candidate fit uses Gram images of the vacuum plus a single
    # S→∂S constraint, calibrated to √(2ΔS).
    factor=Diagonal(sqrt.(max.(F.values,0))) * F.vectors'
    fit=fit_vacuum_generator(factor,calibration,sqrt(2delta_s))
    (coefficients=fit.coefficients, fit=fit, alpha=alpha, delta_s=delta_s,
     vacuum_energy=E0, singlet_energy=p.source_energy[singlet],
     descendant_energy=p.target_energy[descendant],
     vacuum_index=vacuum,singlet_index=singlet,descendant_index=descendant)
end

function analyze_pair(p, coefficients; threshold=0.25)
    out=NamedTuple[]
    M=coefficients[1]*p.overlap_density + coefficients[2]*p.overlap_pair
    for c2 in c2_groups(p.source_c2)
        tgt=findall(i -> abs(p.target_c2[i]-c2)<1e-5,
                    eachindex(p.target_energy))
        if isempty(tgt)
            src=findall(i -> abs(p.source_c2[i]-c2)<1e-5,
                        eachindex(p.source_energy))
            push!(out,(c2=c2,status="missing_L1_C2_target",source_count=length(src),
                       target_count=0,result=nothing))
            continue
        end
        src=findall(i -> abs(p.source_c2[i]-c2)<1e-5 &&
                           p.source_energy[i]<maximum(p.target_energy[tgt])-1e-8,
                    eachindex(p.source_energy))
        isempty(src) && continue
        lowering=M[tgt,src].*[
            p.target_energy[t]<p.source_energy[s]-1e-10 for t in tgt,s in src]
        provisional=real.(eigvals(Hermitian(3 * lowering' * lowering)))
        if count(<=(threshold),provisional)==0
            push!(out,(c2=c2,status="no_mode_below_threshold",
                       source_count=length(src),target_count=length(tgt),
                       k2_values=provisional,result=nothing))
            continue
        end
        chosen=project_channel(M[tgt,src],p.source_energy[src],p.target_energy[tgt];
                               threshold,required_count=1)
        missing_window=Float64[]
        for j in src
            exact=dot(coefficients,p.image_gram[:,:,j]*coefficients)
            captured=sum(abs2,M[tgt,j])
            push!(missing_window,max(exact-captured,0))
        end
        push!(out,(c2=c2,status="projected_saved_window_only",
                   source_count=length(src),target_count=length(tgt),
                   source_indices=src,target_indices=tgt,
                   missing_window_norm2=missing_window,result=chosen))
    end
    out
end

function main(args=ARGS)
    length(args)==3 || error("usage: run_zhou_kk.jl N SPECTRUM_CKPT KK_OUTPUT")
    N=parse(Int,args[1]); root=abspath(args[2]); output=abspath(args[3])
    isdir(root) || error("Missing spectrum checkpoint root")
    mkpath(output)
    segment=checked_checkpoint(joinpath(root,"segment_spaces.ckpt"))
    length(segment.spaces)==3 || error("Unexpected segment-space checkpoint")
    all_pairs=[(a,b) for a in 0:2 for b in a:2]
    selected=if haskey(ENV,"KK_PAIRS")
        [begin
             m=match(r"^(\d):(\d)$",strip(part))
             m===nothing && error("Invalid KK_PAIRS entry: $part")
             (parse(Int,m[1]),parse(Int,m[2]))
         end for part in split(ENV["KK_PAIRS"],",")]
    else
        all_pairs
    end
    all(p->p in all_pairs,selected) && length(unique(selected))==length(selected) ||
        error("KK_PAIRS contains a duplicate or unsupported block")
    (0,0) in selected && (0,1) in selected || error("Calibration needs pairs 0:0 and 0:1")
    pairs=Dict{Tuple{Int,Int},Any}()
    for (a,b) in selected
        pairs[(a,b)]=pair_data(root,segment.spaces,N,a,b,output)
        GC.gc()
    end
    fit=choose_fit(pairs)
    summary=Dict{Tuple{Int,Int},Any}()
    for (block,p) in pairs
        summary[block]=analyze_pair(p,fit.coefficients)
    end
    final=(schema="zhou-kk-summary-v1",N=N,spectrum_root=root,
           generator_coefficients=fit.coefficients,calibration=fit,
           channels=summary,
           angular_coverage="L0→L1 only; L1→L0/L2 and L2→L1/L3 not evaluated",
           casimir_coverage="matched C2 only; irrep aliasing not resolved")
    name=length(selected)==length(all_pairs) ? "summary.ckpt" :
        "summary_"*join(["s$(a)_s$(b)" for (a,b) in selected],"_")*".ckpt"
    save_checkpoint(joinpath(output,name),final)
    println("SAVED KK summary $(joinpath(output,name))")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
