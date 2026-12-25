#!/usr/bin/env julia
using LinearAlgebra
using SHA
include(joinpath(@__DIR__,"run_zhou_spin2_l3_projected.jl"))
using .KKProjection

function validate(out,summary_name,scalar_root,partial_root,selection_path,requirements_path)
    final=checked_checkpoint(joinpath(out,summary_name))
    final.schema=="zhou-kk-spin2-l3-energy-projected-v1" &&
        final.N==10 && final.source_l==2 && final.target_l==(1,2,3) &&
        final.weights==(3/5,1.0,7/5) || error("Wrong L3 projection summary identity")
    final.selection_sha==sha_file(selection_path) &&
        final.requirements_sha==sha_file(requirements_path) ||
        error("Selection/guard source SHA mismatch")
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    partial=checked_checkpoint(joinpath(partial_root,"summary.ckpt"))
    final.scalar_summary_sha==sha_file(joinpath(scalar_root,"summary.ckpt","payload.jls")) &&
        final.partial_summary_sha==sha_file(joinpath(partial_root,"summary.ckpt","payload.jls")) &&
        final.generator_coefficients==scalar.generator_coefficients==partial.generator_coefficients ||
        error("Calibration/partial source mismatch")
    selected=read_selection(selection_path)
    requirements=read_requirements(requirements_path)
    Set(keys(final.channels)) ⊆ Set(keys(selected)) || error("Unselected L3 pair in result")
    for (a,b) in sort(collect(keys(final.channels)))
        key="s$(a)_s$(b)"
        pair=checked_checkpoint(joinpath(out,"pairs",key*".ckpt"))
        row=selected[(a,b)]
        sha_file(joinpath(row.root,"blocks","$(key)_L3","eig.ckpt","payload.jls"))==row.eig_sha &&
            sha_file(joinpath(row.root,"blocks","$(key)_L3","result_h.ckpt","payload.jls"))==row.result_sha &&
            sha_file(joinpath(row.root,"segment_spaces.ckpt","payload.jls"))==SEGMENT_SHA ||
            error("Selected external L3 source payload changed $key")
        pair.schema=="zhou-kk-spin2-l3-projected-pair-v2" && pair.N==10 &&
            pair.a==a && pair.b==b && pair.selection_row_sha==selection_row_sha(row,a,b) &&
            pair.target_eig_sha==row.eig_sha && pair.target_dim==row.dim &&
            length(pair.target_energy)==row.state_count &&
            pair.target_max_h<=1e-6 && pair.target_max_c2<=1e-6 ||
            error("L3 pair identity/residual failure $key")
        old=checked_checkpoint(joinpath(partial_root,"components",
            "$(key)_L2_to_L1.ckpt"))
        pair.source_eig_sha==old.source_eig_sha &&
            pair.source_energy==old.source_energy && pair.source_c2==old.source_c2 ||
            error("L3 source differs from prior partial K² $key")
        ns=length(pair.source_energy);nt=length(pair.target_energy)
        size(pair.overlap_density)==size(pair.overlap_pair)==(nt,ns) &&
            size(pair.exact_image_gram)==(2,2,ns) ||
            error("Wrong L3 overlap/image Gram shape $key")
        c=final.generator_coefficients
        min_gram=Inf;min_capture=Inf
        for j in 1:ns
            G=Hermitian(pair.exact_image_gram[:,:,j])
            λmin=minimum(eigvals(G))
            min_gram=min(min_gram,λmin)
            λmin>=-1e-10 || error("Negative candidate image Gram $key")
            exact=real(dot(c,G*c))
            M=c[1]*pair.overlap_density[:,j]+c[2]*pair.overlap_pair[:,j]
            captured=sum(abs2,M)
            captured<=exact+1e-8*max(1,exact) ||
                error("L3 saved projection exceeds full image norm $key")
            exact>1e-14 && (min_capture=min(min_capture,clamp(captured/exact,0,1)))
        end
        chs=final.channels[(a,b)]
        oldchs=partial.channels[(a,b)]
        length(chs)==length(oldchs) || error("C2 diagnostics count changed $key")
        for (ch,prior) in zip(chs,oldchs)
            ch.c2==prior.c2 || error("C2 row alignment changed")
            prior.status=="partial_lower_bound_only" ||
                (ch.status=="existing_L1_L2_window_unavailable" ||
                 error("Original L1/L2 limitation not preserved"))
            prior.status=="partial_lower_bound_only" || continue
            ids=findall(i->abs(pair.target_c2[i]-ch.c2)<1e-5,
                        eachindex(pair.target_c2))
            if isempty(ids)
                ch.status=="missing_L3_C2_target" || error("Missing L3 C2 not marked")
                continue
            end
            guard=get(requirements,(a,b,ch.c2),nothing)
            guard!==nothing && maximum(pair.target_energy[ids])>=guard-1e-8 ||
                error("L3 target C2 guard not met")
            source=filter(j->pair.source_energy[j]<min(prior.result.target_ceiling,
                maximum(pair.target_energy[ids]))-1e-8,prior.source_ids)
            if isempty(source)
                ch.status=="no_common_three_target_energy_window" ||
                    error("No common energy window status missing")
                continue
            end
            positions=Int[findfirst(==(j),prior.source_ids)::Int for j in source]
            lower=prior.result.k2_partial_matrix[positions,positions]
            M=c[1]*pair.overlap_density[ids,source]+c[2]*pair.overlap_pair[ids,source]
            K=M.*[pair.target_energy[i]<pair.source_energy[j]-1e-10 for i in ids,j in source]
            total=Matrix(Symmetric(lower+(7/5)*(K'*K)))
            minimum(eigvals(Symmetric(total-lower)))>=-1e-8 ||
                error("L3 K² increment not PSD")
            r=ch.result
            r!==nothing && ch.status in ("three_target_energy_projected_saved_window",
                                          "no_mode_below_threshold") ||
                error("Available three-target result missing")
            maximum(abs,r.k2_matrix-total)<1e-8 &&
                maximum(abs,r.k2_values-real.(eigvals(Symmetric(total))))<1e-8 ||
                error("L3 energy-projected K² does not reproduce overlaps")
            minimum(r.k2_values)>=-1e-8 && r.closure_margin>0 &&
                all(isfinite,r.k2_values) ||
                error("L3 K² positivity or energy-window closure failed")
        end
        println("PASS L3 PROJECTED $key source=$ns L3_target=$nt",
                " C2_groups=$(length(chs)) min_Gram_eigenvalue=$min_gram",
                " min_target_capture=",isfinite(min_capture) ? min_capture : "NA",
                " max_L3_H=$(pair.target_max_h) max_L3_C2=$(pair.target_max_c2)")
    end
    println("PASS L3 ENERGY-PROJECTED pair_count=$(length(final.channels))",
            " scope=saved_source_and_verified_target_energy_windows")
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==6 || error("usage: validate_l3_projected.jl OUTPUT SUMMARY_NAME SCALAR PARTIAL SELECTION REQUIREMENTS")
    validate(abspath(ARGS[1]),ARGS[2],abspath(ARGS[3]),abspath(ARGS[4]),
             abspath(ARGS[5]),abspath(ARGS[6]))
end
