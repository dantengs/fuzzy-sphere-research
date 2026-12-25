#!/usr/bin/env julia
# N=4 integration test: crash after one atomically saved g point, then resume.
include(joinpath(@__DIR__, "so5_g_scan.jl"))
using .ZhouGScan
using TOML
using Test

mktempdir() do dir
    config = joinpath(dir, "scan.toml")
    output = joinpath(dir, "resumed.toml")
    clean_output = joinpath(dir, "clean", "clean.toml")
    write(config, """
        N = 4
        mode = "paper_stress"
        g_values = [0.90, 0.9437, 0.98]
        nev = 8
        max_nev = 24
        """)
    cfg = TOML.parsefile(config)
    store = ZhouGScan.SO5GCheckpoint.open_store(config, output)
    prepared = prepare_scan(4, [ZhouGScan.GROUND, ZhouGScan.CURRENT,
                                ZhouGScan.STRESS])
    new_count = Ref(0)
    @test_throws ErrorException scan!(prepared, cfg; store,
        after_new_point = _ -> begin
            new_count[] += 1
            new_count[] == 1 && error("simulated interruption after first checkpoint")
        end)
    @test new_count[] == 1
    saved = ZhouGScan.SO5GCheckpoint.load_point(store, 0.90)
    @test saved !== nothing
    @test isfinite(saved["objective"])
    @test all(w["boundary_cluster_closed"] for w in saved["windows"])
    @test all(w["returned_nev"] >= w["requested_nev"] &&
              w["boundary_h_residual"] <= w["boundary_h_residual_tolerance"] &&
              (w["returned_nev"] == w["dim"] ||
               w["boundary_gap"] > w["boundary_gap_tolerance"])
              for w in saved["windows"])
    first_path = ZhouGScan.SO5GCheckpoint.point_path(store, 0.90)
    first_bytes = read(first_path)
    interrupted = TOML.parsefile(output)
    @test interrupted["status"] == "failed"
    @test length(interrupted["points"]) == 1

    resumed = run_config(config, output)
    @test resumed["status"] == "complete"
    @test resumed["restored_point_count"] == 1
    @test resumed["new_point_count"] == 2
    @test resumed["row_cache_stats"]["hits"] > 0
    @test resumed["row_cache_stats"]["builds"] <
          resumed["row_cache_stats"]["direct_row_requests"]
    @test length(resumed["points"]) == 3
    @test length(resumed["previous_failures"]) == 1
    @test read(first_path) == first_bytes # first g was skipped, not replaced
    @test any(occursin("restored points", warning) for warning in
              resumed["points"][2]["warnings"])
    completed_again = run_config(config, output)
    @test completed_again["status"] == "complete"
    @test read(first_path) == first_bytes

    clean = run_config(config, clean_output)
    @test clean["status"] == "complete"
    @test clean["restored_point_count"] == 0
    @test clean["new_point_count"] == 3
    for (a, b) in zip(resumed["points"], clean["points"])
        @test a["g"] == b["g"]
        @test isapprox(a["objective"], b["objective"]; atol=1e-9, rtol=1e-9)
        for name in ("ground", "current", "stress")
            @test isapprox(a["states"][name]["energy"],
                           b["states"][name]["energy"]; atol=1e-9, rtol=1e-9)
        end
    end
    # A changed config cannot silently overwrite or reuse old point files.
    changed = joinpath(dir, "changed.toml")
    write(changed, replace(read(config, String), "0.98" => "0.99"))
    @test_throws ErrorException ZhouGScan.SO5GCheckpoint.open_store(changed, output)

    # Truncated solve window: preserve the raw C2/energy evidence and no best g.
    coverage_config = joinpath(dir, "coverage.toml")
    coverage_output = joinpath(dir, "coverage-out.toml")
    write(coverage_config, """
        N = 4
        mode = "paper_stress"
        g_values = [0.9437]
        nev = 2
        max_nev = 2
        """)
    @test_throws ZhouGScan.CoverageError run_config(coverage_config, coverage_output)
    coverage = TOML.parsefile(coverage_output)
    @test coverage["status"] == "failed"
    @test !haskey(coverage, "best_evaluated_g")
    @test coverage["failure"]["raw_energies"] isa Vector
    @test coverage["failure"]["raw_c2_expectations"] isa Vector
    @test coverage["failure"]["returned_nev"] == 2

    println("N=4 simulated interruption/resume, fingerprint rejection, and raw coverage passed")
end

# A new plan keeps the old output and reuses only matching physical g points.
mktempdir() do dir
    base = """
        N = 4
        mode = "paper_stress"
        nev = 8
        max_nev = 24
        """
    config_two = joinpath(dir, "two.toml")
    config_three = joinpath(dir, "three.toml")
    config_bracket = joinpath(dir, "bracket.toml")
    output_two = joinpath(dir, "two-result.toml")
    output_three = joinpath(dir, "three-result.toml")
    output_bracket = joinpath(dir, "bracket-result.toml")
    write(config_two, base * "g_values = [0.85, 0.90]\n")
    write(config_three, base * "g_values = [0.85, 0.90, 0.9437]\n")
    write(config_bracket, base * "g_bracket = [0.85, 0.90]\nmax_evals = 4\n")

    first = run_config(config_two, output_two)
    @test first["status"] == "complete"
    @test first["new_point_count"] == 2
    @test first["restored_point_count"] == 0
    old_output_bytes = read(output_two)
    store_two = ZhouGScan.SO5GCheckpoint.open_store(config_two, output_two)
    first_point_path = ZhouGScan.SO5GCheckpoint.point_path(store_two, 0.85)
    first_point_bytes = read(first_point_path)

    store_three = ZhouGScan.SO5GCheckpoint.open_store(config_three, output_three)
    @test store_three.directory == store_two.directory
    @test store_three.physics_fingerprint == store_two.physics_fingerprint
    @test store_three.plan_fingerprint != store_two.plan_fingerprint
    @test_throws ErrorException ZhouGScan.SO5GCheckpoint.open_store(
        config_three, output_two) # a new plan must use a new output path
    second = run_config(config_three, output_three)
    @test second["status"] == "complete"
    @test second["restored_point_count"] == 2
    @test second["new_point_count"] == 1
    @test length(second["points"]) == 3
    @test read(output_two) == old_output_bytes
    @test read(first_point_path) == first_point_bytes
    @test isnan(second["points"][1]["states"]["ground"]["overlap_previous_evaluation"])

    third = run_config(config_bracket, output_bracket)
    @test third["status"] == "complete"
    @test length(third["points"]) == 4
    @test third["restored_point_count"] == 2
    @test third["new_point_count"] == 2
    @test read(output_two) == old_output_bytes

    # Solver precision and fit weights are part of physical identity.
    changed_precision = joinpath(dir, "changed-precision.toml")
    write(changed_precision, base * "c2_tol = 1e-4\ng_values = [0.85]\n")
    precision_store = ZhouGScan.SO5GCheckpoint.open_store(
        changed_precision, joinpath(dir, "precision-result.toml"))
    @test precision_store.directory != store_two.directory
    weighted_one = joinpath(dir, "weighted-one.toml")
    weighted_two = joinpath(dir, "weighted-two.toml")
    target = """
        N = 4
        mode = "weighted_spectrum"
        g_values = [0.85]
        [[fit_targets]]
        name = "stress"
        l = 2
        sa = 0
        sb = 0
        c2 = 0.0
        rank = 1
        delta = 3.0
        """
    write(weighted_one, target * "weight = 1.0\n")
    write(weighted_two, target * "weight = 2.0\n")
    fit_one = ZhouGScan.SO5GCheckpoint.open_store(
        weighted_one, joinpath(dir, "fit-one-result.toml"))
    fit_two = ZhouGScan.SO5GCheckpoint.open_store(
        weighted_two, joinpath(dir, "fit-two-result.toml"))
    @test fit_one.directory != fit_two.directory
    @test fit_one.directory != store_two.directory

    println("N=4 two-point -> three-point -> bracket reuse: restored 2/2, new 1/2; old output unchanged")
end
