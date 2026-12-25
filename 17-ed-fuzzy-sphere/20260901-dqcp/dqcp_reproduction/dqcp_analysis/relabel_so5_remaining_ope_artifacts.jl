#!/usr/bin/env julia

# One-time schema correction after independent review established that the
# current-orthogonalized S-probe ratios are not STT/SSS OPE coefficients when
# lambda_SJJ is nonzero. Numerical values are unchanged; only their meaning and
# column names are corrected.

const RESULT_ROOT = joinpath(
    @__DIR__, "results", "so5_remaining_ope_task_d",
)

const COLUMN_RENAMES = Dict(
    "lambda_sss_density_squared" => "s_diagonal_ratio_density_squared",
    "lambda_stt_density_squared" => "t_diagonal_ratio_density_squared",
    "sss_over_vvt_density_squared" => "s_diagonal_ratio_over_vvt_density_squared",
    "stt_over_vvt_density_squared" => "t_diagonal_ratio_over_vvt_density_squared",
    "lambda_sss_pairing_squared" => "s_diagonal_ratio_pairing_squared",
    "lambda_stt_pairing_squared" => "t_diagonal_ratio_pairing_squared",
    "sss_over_vvt_pairing_squared" => "s_diagonal_ratio_over_vvt_pairing_squared",
    "stt_over_vvt_pairing_squared" => "t_diagonal_ratio_over_vvt_pairing_squared",
    "lambda_sss_fitted" => "s_diagonal_ratio_fitted",
    "lambda_stt_fitted" => "t_diagonal_ratio_fitted",
    "sss_over_vvt_fitted" => "s_diagonal_ratio_over_vvt_fitted",
    "stt_over_vvt_fitted" => "t_diagonal_ratio_over_vvt_fitted",
    "density_current_improvement_beta" => "density_current_orthogonalization_beta",
    "pairing_current_improvement_beta" => "pairing_current_orthogonalization_beta",
    "fitted_current_improvement_beta" => "fitted_current_orthogonalization_beta",
    "max_current_improvement_residual" => "max_current_orthogonality_residual",
    "selected_singlet_operator" => "selected_current_orthogonalized_probe",
    "lambda_sss_selected" => "s_diagonal_ratio_selected",
    "lambda_stt_selected" => "t_diagonal_ratio_selected",
    "sss_over_vvt_selected" => "s_diagonal_ratio_over_vvt_selected",
    "stt_over_vvt_selected" => "t_diagonal_ratio_over_vvt_selected",
    "singlet_operator_spread_sss" => "current_orthogonalized_probe_spread_s",
    "singlet_operator_spread_stt" => "current_orthogonalized_probe_spread_t",
)

function relabel(path)
    lines = readlines(path)
    length(lines) == 2 || error("Expected one data row in $path")
    header = split(lines[1], ',')
    values = split(lines[2], ',')
    length(header) == length(values) || error("Malformed CSV row in $path")
    renamed = [get(COLUMN_RENAMES, name, name) for name in header]
    row = Dict(renamed .=> values)
    row["selected_current_orthogonalized_probe"] =
        "density_squared_current_orthogonalized"
    row["normalization"] =
        "unit_states;paper_VVT;TTT_trace_and_isometric_both_reported;" *
        "S_probe_current_orthogonalized_not_primary"
    row["status"] =
        "TTT_finite_size_provisional_bootstrap_CG_unverified;STT_SSS_not_determined"
    open(path, "w") do io
        println(io, join(renamed, ','))
        println(io, join((row[name] for name in renamed), ','))
    end
end

for nm in 5:8
    relabel(joinpath(RESULT_ROOT, "nm$nm", "remaining_ope.csv"))
end
