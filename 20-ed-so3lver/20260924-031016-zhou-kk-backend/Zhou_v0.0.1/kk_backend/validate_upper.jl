#!/usr/bin/env julia
using LinearAlgebra
using SHA
include(joinpath(@__DIR__,"KKProjection.jl"))
using .KKProjection

function validate(root,partial_root;full=false)
    name=full ? "summary.ckpt" : "summary_s0_s0.ckpt"
    s=checked_checkpoint(joinpath(root,name))
    s.schema=="zhou-kk-spin2-bracket-v1" && s.N==10 &&
        s.source_l==2 && s.full_target_l==(1,2,3) &&
        s.weights==(3/5,1.0,7/5) || error("Wrong upper-bound summary identity")
    partial=checked_checkpoint(joinpath(partial_root,"summary.ckpt"))
    s.partial_summary_sha==open(io->bytes2hex(sha256(io)),
        joinpath(partial_root,"summary.ckpt","payload.jls")) ||
        error("Partial-bound source SHA mismatch")
    expected=full ? Set((a,b) for a in 0:2 for b in a:2) : Set([(0,0)])
    Set(keys(s.channels))==expected || error("Incomplete upper-bound pair coverage")
    all_high=0;all_low=0;all_unknown=0
    for (a,b) in sort(collect(expected))
        key="s$(a)_s$(b)"
        comps=[checked_checkpoint(joinpath(root,"components",
                "$(key)_L2_full_L$(l).ckpt")) for l in 1:3]
        sha=comps[1].source_eig_sha
        ns=length(comps[1].source_energy)
        upper=zeros(Float64,ns,ns)
        for (i,c) in enumerate(comps)
            c.schema=="zhou-kk-spin2-full-image-v1" && c.N==10 &&
                c.a==a && c.b==b && c.target_l==i &&
                c.source_eig_sha==sha && c.generator_sha==s.generator_sha ||
                error("Full-image component identity mismatch $key L'=$i")
            size(c.calibrated_image_gram)==(ns,ns) &&
                size(c.candidate_diag_gram)==(2,2,ns) ||
                error("Wrong full-image Gram shape")
            λmin=minimum(eigvals(Symmetric(c.calibrated_image_gram)))
            λmin>=-1e-8 || error("Negative full-image component Gram")
            upper .+= s.weights[i]*c.calibrated_image_gram
            if i<=2
                old=checked_checkpoint(joinpath(partial_root,"components",
                    "$(key)_L2_to_L$(i).ckpt"))
                maximum(abs,c.candidate_diag_gram-old.image_gram)<1e-8 ||
                    error("Candidate image norm differs from saved L1/L2 component")
            end
        end
        minimum(eigvals(Symmetric(upper)))>=-1e-8 || error("Negative total upper Gram")
        results=s.channels[(a,b)]
        for (new,old) in zip(results,partial.channels[(a,b)])
            new.c2==old.c2 || error("C2 alignment differs")
            old.status=="partial_lower_bound_only" || continue
            ids=old.source_ids
            L=old.result.k2_partial_matrix
            U=Matrix(Symmetric(upper[ids,ids]))
            diff=Matrix(Symmetric(U-L))
            minimum(eigvals(Symmetric(diff)))>=-1e-8 ||
                error("Loewner upper-minus-lower not PSD")
            r=new.result
            r!==nothing && new.status=="rigorous_saved_source_bracket" ||
                error("Available partial channel lacks upper bracket")
            maximum(abs,r.upper_values-real.(eigvals(Symmetric(U))))<1e-9 ||
                error("Upper eigenvalues do not reproduce component Gram")
            all_high+=r.guaranteed_high
            all_low+=r.guaranteed_low
            all_unknown+=r.undetermined
        end
        println("PASS UPPER $key source=$ns full_target_dims=",map(c->c.target_dimension,comps),
                " C2_groups=$(length(results)) min_upper_Gram_eigenvalue=",
                minimum(eigvals(Symmetric(upper))))
    end
    println("PASS BRACKET pairs=$(length(expected)) guaranteed_high=$all_high",
            " guaranteed_low=$all_low undetermined=$all_unknown",
            " caveat=saved_source_subspace_only")
end

length(ARGS) in (2,3) || error("usage: validate_upper.jl OUTPUT PARTIAL [full]")
validate(abspath(ARGS[1]),abspath(ARGS[2]);full=length(ARGS)==3 && ARGS[3]=="full")
