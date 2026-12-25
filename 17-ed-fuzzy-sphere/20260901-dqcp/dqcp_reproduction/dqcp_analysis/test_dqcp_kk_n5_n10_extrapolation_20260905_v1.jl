#!/usr/bin/env julia

using Test
include(joinpath(@__DIR__, "dqcp_kk_n5_n10_extrapolation_20260905_v1.jl"))

@testset "N5-N10 KK input regressions and fits" begin
    mktempdir() do parent
        outdir = joinpath(parent, "analysis")
        result = run_analysis_20260905_v1(outdir)
        snapshot = result.snapshot
        @test [row.nm for row in snapshot] == collect(5:10)
        @test all(row -> row.flavours == 4, snapshot)

        n9 = snapshot[5]
        @test n9.delta_phi == 0.5835629346684862
        @test n9.delta_tprime == 4.3629392455871745
        @test n9.f_s_projected == 0.18525409069163803
        @test n9.f_j_projected == 0.7551674966998888
        @test n9.f_t_projected == 1.180756388957638
        @test n9.f_stress_projected == 0.12094470830722602
        @test n9.f_tprime_projected == 0.056495829285654574
        @test n9.f_tprime_raw_candidate === nothing
        @test n9.remote_manifest_sha256 == N9_MANIFEST_SHA256_20260905_V1
        @test n9.projected_source_semantics ==
            "job93_validated_remote_manifest_values_not_legacy_local_table"
        @test n9.dimension_semantics == "anchor_energy_summary_not_projected_H_expectation"

        n10 = snapshot[6]
        @test (n10.delta_phi, n10.delta_s, n10.delta_t, n10.delta_j,
            n10.delta_stress, n10.delta_tprime) ==
            (0.5852195871960676, 2.8313380189275565, 1.457655440470457,
             2.0, 2.999997650338832, 4.350846783410349)
        @test (n10.f_s_raw, n10.f_j_raw, n10.f_t_raw, n10.f_stress_raw) ==
            (0.19119100418625398, 0.7575851749503075,
             1.1861770872269044, 0.1268928737590513)
        @test (n10.f_tprime_raw_candidate, n10.f_tprime_raw_partner,
            n10.f_tprime_raw_subspace_norm) ==
            (0.05681527583048838, 0.10818859106580601, 0.12219961867574987)
        @test (n10.f_s_projected, n10.f_j_projected, n10.f_t_projected,
            n10.f_stress_projected, n10.f_tprime_projected) ==
            (0.19119100418625395, 0.7575851749503043, 1.1861770872269009,
             0.12689287375905098, 0.06026878699905127)
        @test n10.remote_manifest_sha256 == N10_MANIFEST_SHA256_20260905_V1
        @test n10.tprime_raw_subspace_norm_semantics ==
            "hypot_candidate_partner_not_single_state_OPE_or_sum"

        @test length(result.fits) == 144
        for (observable, _) in OBSERVABLES_20260905_V1
            rows = filter(row -> row.observable == observable, result.fits)
            @test length(rows) == 12
            @test count(row -> startswith(row.fit_id, "M1_LOO_minus_N"), rows) == 6
            @test Set(row.fit_id for row in rows if !startswith(row.fit_id, "M1_LOO")) == Set((
                "M1_N5_10", "M2_N5_10", "M1_N6_10",
                "M2_N6_10", "M1_N7_10", "M2_N7_10",
            ))
            @test all(row -> isfinite(row.delta_infinity) &&
                row.uncertainty_language ==
                    "deterministic_model_window_loo_sensitivity_not_statistical_error_bar", rows)
        end
    end
end

@testset "pending state and bootstrap comparability are fail-closed" begin
    mktempdir() do parent
        outdir = joinpath(parent, "analysis")
        result = run_analysis_20260905_v1(outdir)
        @test length(result.rawrows) == 30
        pending = filter(row -> row.comparison_status ==
            "pending_no_raw_tprime_artifact_do_not_infer", result.rawrows)
        @test length(pending) == 1
        @test only(pending).nm == 9 && only(pending).quantity == "f_tprime"
        @test only(pending).raw_value === nothing
        @test all(row -> row.relative_difference_definition ==
            "abs_projected_minus_raw_over_max_abs_raw_abs_projected_eps", result.rawrows)
        n10_s = only(filter(row -> row.nm == 10 && row.quantity == "f_s", result.rawrows))
        @test n10_s.relative_difference == abs(n10_s.projected_value - n10_s.raw_value) /
            max(abs(n10_s.raw_value), abs(n10_s.projected_value), eps())

        @test length(result.comparisons) == 42
        @test Set(row.observable for row in result.comparisons) == Set((
            "delta_phi", "delta_s", "delta_t", "delta_j", "delta_stress",
            "delta_tprime", "f_s_over_f_t_projected",
        ))
        @test all(row -> row.bootstrap_target != "lambda_eff", result.comparisons)
        tprime = filter(row -> row.observable == "delta_tprime", result.comparisons)
        @test all(row -> row.identity_status == "ordered_non_identifying", tprime)
        ratios = filter(row -> row.observable == "f_s_over_f_t_projected", result.comparisons)
        @test all(row -> row.comparison_mode == "conditional_direct_magnitude_ratio" &&
            row.identity_status == "conditional_missing_full_2pt_CG_phase_mapping", ratios)

        forbidden = filter(row -> row.comparison_target == "bootstrap_lambda_eff", result.matrix)
        @test length(forbidden) == 5
        @test all(row -> !row.comparable && occursin("not the bootstrap root lambda_eff", row.reason), forbidden)
        @test !any(row -> row.comparable && row.comparison_target == "bootstrap_lambda_eff", result.matrix)
        @test any(row -> row.quantity == "N6_N8_V_over_U_sensitivity" &&
            !row.comparable && occursin("no mirrored /nfs", row.reason), result.matrix)
        @test all(row -> row.passed, result.validation)

        report = read(joinpath(outdir, "report.md"), String)
        @test occursin("not an N=10 full-spectrum KK census", report)
        @test occursin("non-statistical ansatz/window/LOO diagnostic", report)
        @test occursin("/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/vu_lowN_holdout", report)
        legacy_prefix = join(("/nfs", "node2", "ssd"), "/")
        @test !occursin(legacy_prefix, report)
        @test occursin("no sensitivity values are invented", report)
        @test occursin("Release status: CONDITIONAL", report)
        @test occursin("anchor-energy summaries", report)
        @test occursin("neither a single-state OPE coefficient nor a sum", report)
        @test occursin("abs(projected-raw)/max(abs(raw),abs(projected),eps())", report)

        manifest = readlines(joinpath(outdir, "sha256.txt"))
        @test length(manifest) == length(OUTPUT_NAMES_20260905_V1)
        for (line, name) in zip(manifest, OUTPUT_NAMES_20260905_V1)
            @test line == "$(sha256_file_20260905_v1(joinpath(outdir, name)))  $name"
        end
        @test_throws ErrorException run_analysis_20260905_v1(outdir)
    end
end
