#!/usr/bin/env julia
using LinearAlgebra
using SHA
include(joinpath(@__DIR__,"KKProjection.jl"))
using .KKProjection

function validate(root,scalar_root,spin1_root;full=false)
    name=full ? "summary.ckpt" : "summary_s0_s0.ckpt"
    result=checked_checkpoint(joinpath(root,name))
    result.schema=="zhou-kk-spin2-partial-summary-v1" && result.N==10 &&
        result.source_l==2 && result.available_target_l==(1,2) &&
        result.missing_target_l==3 && result.lower_bound ||
        error("Wrong spin-two lower-bound identity")
    result.weights_available==(3/5,1.0) && result.missing_weight==7/5 ||
        error("Wrong rank-one angular weights")
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    spin1=checked_checkpoint(joinpath(spin1_root,"summary.ckpt"))
    result.generator_coefficients==scalar.generator_coefficients==spin1.generator_coefficients ||
        error("Different generator calibration")
    result.scalar_summary_sha==open(io->bytes2hex(sha256(io)),
        joinpath(scalar_root,"summary.ckpt","payload.jls")) &&
    result.spin1_summary_sha==open(io->bytes2hex(sha256(io)),
        joinpath(spin1_root,"summary.ckpt","payload.jls")) ||
        error("Summary SHA binding mismatch")
    expected=full ? Set((a,b) for a in 0:2 for b in a:2) : Set([(0,0)])
    Set(keys(result.channels))==expected || error("Incomplete L2 pair coverage")
    for (a,b) in sort(collect(expected))
        key="s$(a)_s$(b)"
        comps=[checked_checkpoint(joinpath(root,"components",
                "$(key)_L2_to_L$(l).ckpt")) for l in 1:2]
        source_sha=comps[1].source_eig_sha
        source_E=comps[1].source_energy
        min_gram=Inf;min_capture=Inf
        for (index,comp) in enumerate(comps)
            l=index
            comp.schema=="zhou-kk-spin2-partial-component-v1" &&
                comp.N==10 && comp.a==a && comp.b==b && comp.target_l==l &&
                comp.generator_sha==result.generator_sha &&
                comp.source_eig_sha==source_sha && comp.source_energy==source_E ||
                error("Component identity mismatch $key L'=$l")
            ns=length(source_E);nt=length(comp.target_energy)
            size(comp.overlap_density)==size(comp.overlap_pair)==(nt,ns) &&
                size(comp.image_gram)==(2,2,ns) || error("Wrong overlap shape")
            comp.source_max_h<=1e-6 && comp.source_max_c2<=1e-6 &&
                comp.target_max_h<=1e-6 && comp.target_max_c2<=1e-6 ||
                error("Input residual gate failed")
            c=result.generator_coefficients
            for j in 1:ns
                G=Hermitian(comp.image_gram[:,:,j])
                λmin=minimum(eigvals(G))
                min_gram=min(min_gram,λmin)
                λmin>=-1e-10 || error("Negative image Gram")
                exact=real(dot(c,G*c))
                amplitude=c[1]*comp.overlap_density[:,j]+c[2]*comp.overlap_pair[:,j]
                captured=sum(abs2,amplitude)
                captured<=exact+1e-8*max(1,exact) ||
                    error("Target overlap exceeds exact image norm")
                exact>1e-14 && (min_capture=min(min_capture,clamp(captured/exact,0,1)))
            end
        end
        old=checked_checkpoint(joinpath(spin1_root,"components",
            "$(key)_L1_to_L2.ckpt"))
        old.source_eig_sha==comps[1].target_eig_sha &&
            old.target_eig_sha==comps[1].source_eig_sha ||
            error("Different spin-one/spin-two eigenstates")
        for (new,back) in ((comps[1].overlap_density,old.overlap_density),
                           (comps[1].overlap_pair,old.overlap_pair))
            maximum(abs,new .+ sqrt(5/3).*back')<1e-8 ||
                error("L2→L1 reduced Hermiticity failed")
        end
        for M in (comps[2].overlap_density,comps[2].overlap_pair)
            maximum(abs,M-M')<1e-8 || error("L2→L2 reduced Hermiticity failed")
        end
        channels=result.channels[(a,b)]
        !isempty(channels) || error("No C2 diagnostics")
        for ch in channels
            ch.missing_L3===true || error("L3 omission not marked")
            ch.status in ("partial_lower_bound_only",
                          "missing_saved_L1_or_L2_target",
                          "no_closed_saved_energy_window") ||
                error("Unknown partial-bound status")
            ch.result===nothing && continue
            values=ch.result.k2_partial_values
            all(isfinite,values) && minimum(values)>=-1e-8 ||
                error("Invalid partial K² spectrum")
        end
        println("PASS L2 PARTIAL $key source=$(length(source_E))",
                " target_counts=",map(c->length(c.target_energy),comps),
                " C2_groups=$(length(channels)) min_Gram_eigenvalue=$min_gram",
                " min_target_capture=",isfinite(min_capture) ? min_capture : "NA")
    end
    println("PASS L2 PARTIAL pair_count=$(length(expected)) missing_L3=explicit_lower_bound")
end

length(ARGS) in (3,4) || error("usage: validate_spin2_partial.jl OUTPUT SCALAR SPIN1 [full]")
validate(abspath(ARGS[1]),abspath(ARGS[2]),abspath(ARGS[3]);
         full=length(ARGS)==4 && ARGS[4]=="full")
