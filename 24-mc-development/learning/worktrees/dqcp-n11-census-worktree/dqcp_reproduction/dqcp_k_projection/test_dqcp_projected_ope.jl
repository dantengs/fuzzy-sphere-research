#!/usr/bin/env julia

using Test

function read_single_csv(path)
    lines = readlines(path)
    length(lines) == 2 || error("Expected one CSV data row in $path")
    names = Symbol.(split(lines[1], ','))
    values = split(lines[2], ',')
    length(names) == length(values) || error("Malformed CSV $path")
    return Dict(names .=> values)
end

root = @__DIR__
projected_path = joinpath(root, "results", "nm5_projected_ope", "projected_ope.csv")
legacy_path = joinpath(root, "..", "dqcp_analysis", "results", "so5_dqcp_ope_nm5.csv")
isfile(projected_path) || error("Run the N=5 projected OPE smoke test first: $projected_path")
isfile(legacy_path) || error("Missing legacy OPE regression file: $legacy_path")

projected = read_single_csv(projected_path)
legacy = read_single_csv(legacy_path)
number(row, name) = parse(Float64, row[name])

@testset "SO(5) DQCP projected OPE artifact" begin
    @test projected[:model_id] == "so5_dqcp_sp4_half_filled"
    @test projected[:nm] == "5"
    @test projected[:selected_generator] == "fitted_dqcp_generator"
    @test projected[:status] == "dqcp_projected_ope_validated"
    @test projected[:normalization] == "paper_unit_2pt"

    mapping = (
        (:f_phi_phi_s, :f_phi_phi_s_raw, :f_phi_phi_s_projected),
        (:f_phi_phi_j, :f_phi_phi_j_raw, :f_phi_phi_j_projected),
        (:f_phi_phi_t, :f_phi_phi_t_raw, :f_phi_phi_t_projected),
        (:f_phi_phi_stress, :f_phi_phi_stress_raw, :f_phi_phi_stress_projected),
    )
    for (legacy_name, raw_name, projected_name) in mapping
        @test isapprox(
            number(projected, raw_name), number(legacy, legacy_name);
            atol=1e-8, rtol=1e-8,
        )
        @test isapprox(
            number(projected, projected_name), number(projected, raw_name);
            atol=1e-10, rtol=1e-10,
        )
    end

    @test number(projected, :max_projection_norm_error) <= 1e-10
    @test number(projected, :max_projection_phase_imaginary_fraction) <= 1e-10
    @test number(projected, :max_projection_orthogonality_error) <= 1e-10
    @test number(projected, :max_k2_subspace_residual) <= 1e-10
    @test number(projected, :tprime_transform_relative_error) <= 1e-10
    @test number(projected, :max_ope_conjugacy_error) <= 1e-8
    @test number(projected, :k2_tprime_projected) <= number(projected, :k2_threshold)
    @test isfinite(number(projected, :f_phi_phi_tprime_projected))
    @test number(projected, :f_phi_phi_tprime_projected) > 0
    @test isapprox(
        number(projected, :f_phi_phi_tprime_projected),
        number(projected, :f_phi_phi_tprime_projected_back);
        atol=1e-10, rtol=1e-10,
    )
end
