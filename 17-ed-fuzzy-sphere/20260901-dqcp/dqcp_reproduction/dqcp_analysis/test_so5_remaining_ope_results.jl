using Test

const RESULT_ROOT = joinpath(
    @__DIR__, "results", "so5_remaining_ope_task_d",
)

function read_single_csv_row(path)
    lines = readlines(path)
    length(lines) == 2 || error("Expected one data row in $path")
    header = split(lines[1], ',')
    values = split(lines[2], ',')
    length(header) == length(values) || error("Malformed CSV row in $path")
    return Dict(header .=> values)
end

number(row, name) = parse(Float64, row[name])

@testset "SO(5) remaining-OPE finite-size artifacts" begin
    for nm in 5:8
        path = joinpath(RESULT_ROOT, "nm$nm", "remaining_ope.csv")
        @test isfile(path)
        row = read_single_csv_row(path)

        @test row["model_id"] == "so5_dqcp_sp4_half_filled"
        @test parse(Int, row["nm"]) == nm
        @test row["selected_current_orthogonalized_probe"] ==
            "density_squared_current_orthogonalized"
        @test row["raw_energy_density_status"] == "zero_vacuum_to_S_overlap_unusable"
        @test row["status"] ==
            "TTT_finite_size_provisional_bootstrap_CG_unverified;STT_SSS_not_determined"
        @test !any(contains(lowercase(name), "atlas") for name in keys(row))
        @test !any(startswith(name, "lambda_sss") for name in keys(row))
        @test !any(startswith(name, "lambda_stt") for name in keys(row))

        @test number(row, "f_vvt") > 0
        @test abs(number(row, "raw_energy_density_overlap")) <= 1e-8
        @test number(row, "max_current_orthogonality_residual") <= 1e-8
        @test number(row, "current_orthogonalized_probe_spread_s") <= 1e-8
        @test number(row, "current_orthogonalized_probe_spread_t") <= 1e-8
        @test number(row, "max_hermiticity_error") <= 1e-8
        @test abs(number(row, "tensor_zero_weight_vacuum")) <= 1e-8
        @test number(row, "tensor_f_conjugacy_error") <= 1e-8
        @test number(row, "tensor_overlap_norm_error") <= 1e-8
        @test number(row, "tensor_phase_tie_error") <= 1e-8
        @test number(row, "ttt_wigner_eckart_relative_error") <= 1e-8
        @test isapprox(number(row, "ttt_component_zero_over_weight"), 2.0; atol=1e-8)
        @test isapprox(
            number(row, "ttt_trace_weight_over_vvt") /
                number(row, "ttt_isometric_scale"),
            number(row, "ttt_isometric_weight_over_vvt");
            atol=1e-10,
        )
        @test isapprox(
            number(row, "s_diagonal_ratio_over_vvt_density_squared"),
            number(row, "s_diagonal_ratio_over_vvt_pairing_squared");
            atol=1e-8,
        )
        @test isapprox(
            number(row, "t_diagonal_ratio_over_vvt_density_squared"),
            number(row, "t_diagonal_ratio_over_vvt_pairing_squared");
            atol=1e-8,
        )
        @test row["generator_fit_accepted"] == "true"
        @test row["k2_singlet_accepted"] == "true"
        @test row["k2_tensor_accepted"] == "true"
    end

    fit_diagnostics = read(joinpath(RESULT_ROOT, "fit_diagnostics.csv"), String)
    @test !occursin("current_orthogonalized", fit_diagnostics)
    @test !occursin("lambda_stt", fit_diagnostics)
    @test !occursin("lambda_sss", fit_diagnostics)
end
