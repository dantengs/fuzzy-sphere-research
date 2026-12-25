#!/usr/bin/env julia
using LinearAlgebra
using SHA
include(joinpath(@__DIR__,"KKProjection.jl"))
using .KKProjection

function validate(root,scalar_root;full=false)
    name=full ? "summary.ckpt" : "summary_s0_s0.ckpt"
    result=checked_checkpoint(joinpath(root,name))
    result.schema=="zhou-kk-spin1-summary-v1" && result.N==10 &&
        result.source_l==1 && result.target_l==(0,1,2) ||
        error("Wrong spin-one summary identity")
    result.weights==(1/3,1.0,5/3) || error("Wrong Clebsch-Gordan weights")
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    result.scalar_summary_sha==open(io->bytes2hex(sha256(io)),
        joinpath(scalar_root,"summary.ckpt","payload.jls")) ||
        error("Different scalar KK calibration source")
    result.generator_coefficients==scalar.generator_coefficients ||
        error("Different generator coefficients")
    expected=full ? Set((a,b) for a in 0:2 for b in a:2) : Set([(0,0)])
    Set(keys(result.channels))==expected || error("Incomplete pair coverage")
    for (a,b) in sort(collect(expected))
        key="s$(a)_s$(b)"
        comps=[checked_checkpoint(joinpath(root,"components",
                "$(key)_L1_to_L$(l).ckpt")) for l in 0:2]
        source_sha=comps[1].source_eig_sha
        source_E=comps[1].source_energy
        source_C2=comps[1].source_c2
        min_gram=Inf
        min_capture=Inf
        for (index,comp) in enumerate(comps)
            l=index-1
            comp.schema=="zhou-kk-spin1-component-v1" && comp.N==10 &&
                comp.a==a && comp.b==b && comp.target_l==l &&
                comp.generator_sha==result.generator_sha &&
                comp.source_eig_sha==source_sha && comp.source_energy==source_E &&
                comp.source_c2==source_C2 || error("Component identity mismatch $key L'=$l")
            ns=length(comp.source_energy);nt=length(comp.target_energy)
            size(comp.overlap_density)==size(comp.overlap_pair)==(nt,ns) &&
                size(comp.image_gram)==(2,2,ns) || error("Wrong component shape $key L'=$l")
            comp.source_max_h<=1e-6 && comp.source_max_c2<=1e-6 &&
                comp.target_max_h<=1e-6 && comp.target_max_c2<=1e-6 ||
                error("Input eigenstate residual exceeded $key L'=$l")
            for j in 1:ns
                G=Hermitian(comp.image_gram[:,:,j])
                λmin=minimum(eigvals(G))
                min_gram=min(min_gram,λmin)
                λmin>=-1e-10 || error("Negative image Gram $key L'=$l source=$j")
                c=result.generator_coefficients
                exact=real(dot(c,G*c))
                amplitude=c[1]*comp.overlap_density[:,j]+c[2]*comp.overlap_pair[:,j]
                captured=sum(abs2,amplitude)
                captured<=exact+1e-8*max(1,exact) ||
                    error("Saved target projection exceeds full action norm")
                exact>1e-14 && (min_capture=min(min_capture,clamp(captured/exact,0,1)))
            end
        end
        old=checked_checkpoint(joinpath(scalar_root,"pairs",key*".ckpt"))
        old.source_eig_sha==comps[1].target_eig_sha &&
            old.target_eig_sha==comps[1].source_eig_sha ||
            error("Scalar/spin-one eigensystems differ")
        for (new,back) in ((comps[1].overlap_density,old.overlap_density),
                           (comps[1].overlap_pair,old.overlap_pair))
            maximum(abs,new .+ sqrt(3).*back')<1e-8 ||
                error("L1→L0 reduced Hermiticity failed")
        end
        for M in (comps[2].overlap_density,comps[2].overlap_pair)
            maximum(abs,M-M')<1e-8 || error("L1→L1 reduced Hermiticity failed")
        end
        channels=result.channels[(a,b)]
        !isempty(channels) || error("Missing C2 diagnostics")
        for ch in channels
            ch.status in ("projected_three_target_saved_window_only",
                          "no_mode_below_threshold",
                          "missing_angular_or_C2_target",
                          "no_closed_source_energy_window") ||
                error("Unknown spin-one C2 status")
            ch.result===nothing && continue
            vals=ch.result.k2_values
            all(isfinite,vals) && minimum(vals)>=-1e-8 ||
                error("Invalid spin-one K² spectrum $key C2=$(ch.c2)")
        end
        println("PASS SPIN1 $key source=$(length(source_E))",
                " target_counts=",map(c->length(c.target_energy),comps),
                " C2_groups=$(length(channels)) min_Gram_eigenvalue=$min_gram",
                " min_target_capture=",isfinite(min_capture) ? min_capture : "NA",
                " max_H_residual=",maximum(max(c.source_max_h,c.target_max_h) for c in comps),
                " max_C2_residual=",maximum(max(c.source_max_c2,c.target_max_c2) for c in comps))
    end
    println("PASS SPIN1 pair_count=$(length(expected)) L1→0/1/2 finite saved-window KK")
end

length(ARGS) in (2,3) || error("usage: validate_spin1.jl OUTPUT SCALAR [full]")
validate(abspath(ARGS[1]),abspath(ARGS[2]);full=length(ARGS)==3 && ARGS[3]=="full")
