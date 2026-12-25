#!/usr/bin/env julia
using LinearAlgebra
include(joinpath(@__DIR__,"KKProjection.jl"))
using .KKProjection

function nearest_ids(values, expected; tolerance=1e-8)
    ids=[argmin(abs.(values .- x)) for x in expected]
    all(abs(values[i]-x)<tolerance for (i,x) in zip(ids,expected)) ||
        error("Historical state-energy match failed")
    length(unique(ids))==length(ids) || error("Historical state-energy match is not one-to-one")
    ids
end

function validate(root)
    final=checked_checkpoint(joinpath(root,"summary.ckpt"))
    final.schema=="zhou-kk-summary-v1" && final.N==10 || error("Wrong summary identity")
    expected_pairs=Set((a,b) for a in 0:2 for b in a:2)
    Set(keys(final.channels))==expected_pairs || error("Incomplete six-pair coverage")
    old_coeff=[-678.8481390009334,647.4376803695202]
    norm(final.generator_coefficients-old_coeff)<1e-8 || error("Old generator coefficients not reproduced")
    for (a,b) in sort(collect(expected_pairs))
        key="s$(a)_s$(b)"
        pair=checked_checkpoint(joinpath(root,"pairs",key*".ckpt"))
        pair.schema=="zhou-kk-pair-v1" && pair.N==10 && pair.key==key ||
            error("Wrong pair identity: $key")
        ns=length(pair.source_energy); nt=length(pair.target_energy)
        size(pair.overlap_density)==size(pair.overlap_pair)==(nt,ns) ||
            error("Wrong overlap dimensions: $key")
        size(pair.image_gram)==(2,2,ns) || error("Wrong Gram shape: $key")
        all(isfinite,pair.overlap_density) && all(isfinite,pair.overlap_pair) &&
            all(isfinite,pair.image_gram) || error("Nonfinite operator data: $key")
        smallest_gram_eigenvalue=Inf
        captures=Float64[]
        c=final.generator_coefficients
        for j in 1:ns
            G=Hermitian(pair.image_gram[:,:,j])
            λmin=minimum(eigvals(G))
            smallest_gram_eigenvalue=min(smallest_gram_eigenvalue,λmin)
            λmin>=-1e-10 || error("Negative image Gram: $key source=$j")
            exact=real(dot(c,G*c))
            amplitude=c[1]*pair.overlap_density[:,j]+c[2]*pair.overlap_pair[:,j]
            captured=sum(abs2,amplitude)
            captured<=exact+1e-8*max(1,exact) ||
                error("Target overlap exceeds exact image norm: $key source=$j")
            exact>1e-14 && push!(captures,clamp(captured/exact,0,1))
        end
        source_result=checked_checkpoint(joinpath(final.spectrum_root,"blocks",
                                               key*"_L0","result_h.ckpt"))
        target_result=checked_checkpoint(joinpath(final.spectrum_root,"blocks",
                                               key*"_L1","result_h.ckpt"))
        length(source_result.rows)==ns && length(target_result.rows)==nt ||
            error("Saved diagnostics count mismatch: $key")
        max_h=maximum(r.rh for r in (source_result.rows...,target_result.rows...))
        max_c2=maximum(r.rc for r in (source_result.rows...,target_result.rows...))
        max_h<=1e-6 && max_c2<=1e-6 || error("Input state residual gate failed: $key")
        channels=final.channels[(a,b)]
        !isempty(channels) || error("No Casimir-channel diagnostics: $key")
        for channel in channels
            channel.status in ("projected_saved_window_only",
                               "missing_L1_C2_target",
                               "no_mode_below_threshold") ||
                error("Unknown physical coverage status: $key")
            if channel.status=="projected_saved_window_only"
                all(isfinite,channel.result.k2_values) &&
                    minimum(channel.result.k2_values)>=-1e-8 ||
                    error("Invalid K² spectrum: $key C2=$(channel.c2)")
                all(isfinite,channel.result.energy_residuals) &&
                    all(x->x>=0,channel.missing_window_norm2) ||
                    error("Invalid projection residuals: $key C2=$(channel.c2)")
            end
        end
        vacuum_leakage=(a,b)==(0,0) ? final.calibration.fit.leakage : nothing
        println("PASS PAIR $key source=$ns target=$nt channels=$(length(channels))",
                " max_H_residual=$max_h max_C2_residual=$max_c2",
                " minimum_Gram_eigenvalue=$smallest_gram_eigenvalue",
                " target_capture_fraction_min=",isempty(captures) ? "NA" : minimum(captures),
                " target_capture_fraction_mean=",isempty(captures) ? "NA" : sum(captures)/length(captures),
                " vacuum_leakage=",vacuum_leakage===nothing ? "NA_no_vacuum_in_pair" : vacuum_leakage)
    end
    p=checked_checkpoint(joinpath(root,"pairs","s0_s0.ckpt"))
    source=nearest_ids(p.source_energy,[13.317396353877824,17.915367585776476,
                                        21.526308702185347,22.904737642372975])
    target=nearest_ids(p.target_energy,[19.669014621794513,22.892479357865348,
                                        23.222436465809345])
    c=final.generator_coefficients
    K=c[1]*p.overlap_density[target,source]+c[2]*p.overlap_pair[target,source]
    K .*= [p.target_energy[t]<p.source_energy[s]-1e-10 for t in target,s in source]
    measured=real.(eigvals(Hermitian(3*K'*K)))
    old=[0.0,0.0,0.011490766621184534,8.931738453567624]
    maximum(abs,measured-old)<1e-9 || error("Historical K² window mismatch")
    println("PASS OLD SINGLET WINDOW K²=",measured)
    println("PASS N10 six-pair L0→L1 saved-window KK; L1/L2 source components remain uncovered")
end

length(ARGS)==1 || error("usage: validate_full.jl OUTPUT_ROOT")
validate(abspath(ARGS[1]))
