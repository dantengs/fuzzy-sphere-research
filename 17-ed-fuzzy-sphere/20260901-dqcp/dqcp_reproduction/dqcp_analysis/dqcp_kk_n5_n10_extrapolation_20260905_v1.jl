#!/usr/bin/env julia

using LinearAlgebra
using SHA

const ANALYSIS_MODEL_20260905_V1 = "so5_dqcp_sp4_half_filled"
const ANALYSIS_CONTRACT_20260905_V1 = "dqcp-kk-n5-n10-extrapolation/v1"
const N9_MANIFEST_SHA256_20260905_V1 =
    "43bc969f6e53deef31eec2643d11fc29815c360e87c8429ed317aa01fa49d09d"
const N10_MANIFEST_SHA256_20260905_V1 =
    "5ce72d61d73cf608dd48e3f140c7a328eac38f0b4019efd5c0a42114c9b8ee92"
const OUTPUT_NAMES_20260905_V1 = (
    "input_snapshot.csv", "fits.csv", "raw_vs_projected.csv",
    "bootstrap_comparison.csv", "comparability_matrix.csv",
    "provenance.csv", "validation.csv", "report.md",
)

function sha256_file_20260905_v1(path)
    open(path, "r") do io
        return bytes2hex(sha256(io))
    end
end

function read_csv_20260905_v1(path)
    lines = readlines(path)
    while !isempty(lines) && isempty(last(lines))
        pop!(lines)
    end
    length(lines) >= 2 || error("CSV has no rows: $path")
    header = Symbol.(split(lines[1], ','))
    length(unique(header)) == length(header) || error("duplicate CSV columns: $path")
    rows = Dict{Symbol, String}[]
    for (line_number, line) in enumerate(lines[2:end])
        isempty(line) && error("blank CSV row $(line_number + 1): $path")
        values = split(line, ','; keepempty=true)
        length(values) == length(header) || error("malformed CSV row $(line_number + 1): $path")
        push!(rows, Dict(zip(header, values)))
    end
    return rows
end

function csv_value_20260905_v1(value)
    value === nothing && return ""
    value === missing && return ""
    value isa Bool && return lowercase(string(value))
    value isa AbstractFloat && return repr(Float64(value))
    text = string(value)
    (occursin(',', text) || occursin('\n', text) || occursin('\r', text)) &&
        error("output CSV fields must not contain delimiters")
    return text
end

function write_csv_20260905_v1(path, rows)
    isempty(rows) && error("refuse empty CSV: $path")
    names = keys(first(rows))
    all(keys(row) == names for row in rows) || error("inconsistent CSV row schema: $path")
    ispath(path) && error("refuse existing output file: $path")
    open(path, "w") do io
        println(io, join(string.(names), ','))
        for row in rows
            println(io, join((csv_value_20260905_v1(value) for value in values(row)), ','))
        end
    end
    return path
end

finite_parse_20260905_v1(row, field) = begin
    value = parse(Float64, row[field])
    isfinite(value) || error("nonfinite $field")
    value
end

function source_paths_20260905_v1()
    analysis = @__DIR__
    project = dirname(analysis)
    projected = Dict(n => joinpath(project, "dqcp_k_projection", "results",
        "nm$(n)_projected_ope", "projected_ope.csv") for n in 5:8)
    baseline = joinpath(analysis, "results", "n6789_spectrum_extrapolation_bootstrap")
    return (
        analysis=analysis, project=project, projected=projected,
        n9=joinpath(analysis, "results", "so5_dqcp_ope_nm9.csv"),
        parameters=joinpath(analysis, "reference", "bootstrap_lambda19_parameters.csv"),
        roots=joinpath(analysis, "reference", "bootstrap_lambda19_roots.csv"),
        declared=joinpath(analysis, "reference", "bootstrap_fuzzy_declared_pairs.csv"),
        baseline=baseline,
    )
end

function local_projected_row_20260905_v1(path, nm)
    rows = read_csv_20260905_v1(path)
    length(rows) == 1 || error("expected one projected OPE row: $path")
    row = only(rows)
    parse(Int, row[:nm]) == nm || error("N mismatch in $path")
    row[:model_id] == ANALYSIS_MODEL_20260905_V1 || error("model mismatch in $path")
    return (
        nm=nm, flavours=4,
        delta_phi=finite_parse_20260905_v1(row, :delta_phi),
        delta_s=finite_parse_20260905_v1(row, :delta_s),
        delta_t=finite_parse_20260905_v1(row, :delta_t),
        delta_j=finite_parse_20260905_v1(row, :delta_j),
        delta_stress=finite_parse_20260905_v1(row, :delta_stress),
        delta_tprime=finite_parse_20260905_v1(row, :delta_tprime_projected),
        f_s_raw=finite_parse_20260905_v1(row, :f_phi_phi_s_raw),
        f_j_raw=finite_parse_20260905_v1(row, :f_phi_phi_j_raw),
        f_t_raw=finite_parse_20260905_v1(row, :f_phi_phi_t_raw),
        f_stress_raw=finite_parse_20260905_v1(row, :f_phi_phi_stress_raw),
        f_tprime_raw_candidate=finite_parse_20260905_v1(row, :f_phi_phi_tprime_raw_candidate),
        f_tprime_raw_partner=finite_parse_20260905_v1(row, :f_phi_phi_tprime_raw_partner),
        f_tprime_raw_subspace_norm=finite_parse_20260905_v1(row, :f_phi_phi_tprime_raw_subspace_norm),
        f_s_projected=finite_parse_20260905_v1(row, :f_phi_phi_s_projected),
        f_j_projected=finite_parse_20260905_v1(row, :f_phi_phi_j_projected),
        f_t_projected=finite_parse_20260905_v1(row, :f_phi_phi_t_projected),
        f_stress_projected=finite_parse_20260905_v1(row, :f_phi_phi_stress_projected),
        f_tprime_projected=finite_parse_20260905_v1(row, :f_phi_phi_tprime_projected),
        tprime_raw_status="subspace_components_available_not_single_state_identity",
        dimension_semantics="anchor_energy_summary_not_projected_H_expectation",
        projected_source_semantics="validated_local_projected_artifact",
        tprime_raw_subspace_norm_semantics="hypot_candidate_partner_not_single_state_OPE_or_sum",
        source_artifact=replace(relpath(path, @__DIR__), '\\' => '/'),
        source_artifact_sha256=sha256_file_20260905_v1(path),
        remote_manifest_sha256="",
    )
end

function input_snapshot_20260905_v1(paths)
    rows = NamedTuple[local_projected_row_20260905_v1(paths.projected[n], n) for n in 5:8]
    n9rows = read_csv_20260905_v1(paths.n9)
    length(n9rows) == 1 || error("expected one N9 OPE row")
    n9 = only(n9rows)
    parse(Int, n9[:nm]) == 9 || error("N9 input identity mismatch")
    push!(rows, (
        nm=9, flavours=4,
        delta_phi=finite_parse_20260905_v1(n9, :delta_phi),
        delta_s=finite_parse_20260905_v1(n9, :delta_s),
        delta_t=finite_parse_20260905_v1(n9, :delta_t),
        delta_j=finite_parse_20260905_v1(n9, :delta_j),
        delta_stress=finite_parse_20260905_v1(n9, :delta_stress),
        delta_tprime=4.3629392455871745,
        f_s_raw=finite_parse_20260905_v1(n9, :f_phi_phi_s),
        f_j_raw=finite_parse_20260905_v1(n9, :f_phi_phi_j),
        f_t_raw=finite_parse_20260905_v1(n9, :f_phi_phi_t),
        f_stress_raw=finite_parse_20260905_v1(n9, :f_phi_phi_stress),
        f_tprime_raw_candidate=nothing, f_tprime_raw_partner=nothing,
        f_tprime_raw_subspace_norm=nothing,
        f_s_projected=0.18525409069163803,
        f_j_projected=0.7551674966998888,
        f_t_projected=1.180756388957638,
        f_stress_projected=0.12094470830722602,
        f_tprime_projected=0.056495829285654574,
        tprime_raw_status="pending_no_raw_tprime_artifact_do_not_infer",
        dimension_semantics="anchor_energy_summary_not_projected_H_expectation",
        projected_source_semantics="job93_validated_remote_manifest_values_not_legacy_local_table",
        tprime_raw_subspace_norm_semantics="pending_not_available",
        source_artifact=replace(relpath(paths.n9, @__DIR__), '\\' => '/'),
        source_artifact_sha256=sha256_file_20260905_v1(paths.n9),
        remote_manifest_sha256=N9_MANIFEST_SHA256_20260905_V1,
    ))
    push!(rows, (
        nm=10, flavours=4,
        delta_phi=0.5852195871960676, delta_s=2.8313380189275565,
        delta_t=1.457655440470457, delta_j=2.0,
        delta_stress=2.999997650338832, delta_tprime=4.350846783410349,
        f_s_raw=0.19119100418625398, f_j_raw=0.7575851749503075,
        f_t_raw=1.1861770872269044, f_stress_raw=0.1268928737590513,
        f_tprime_raw_candidate=0.05681527583048838,
        f_tprime_raw_partner=0.10818859106580601,
        f_tprime_raw_subspace_norm=0.12219961867574987,
        f_s_projected=0.19119100418625395,
        f_j_projected=0.7575851749503043,
        f_t_projected=1.1861770872269009,
        f_stress_projected=0.12689287375905098,
        f_tprime_projected=0.06026878699905127,
        tprime_raw_status="subspace_components_available_not_single_state_identity",
        dimension_semantics="anchor_energy_summary_not_projected_H_expectation",
        projected_source_semantics="validated_N10_remote_manifest_values",
        tprime_raw_subspace_norm_semantics="hypot_candidate_partner_not_single_state_OPE_or_sum",
        source_artifact="remote_validated_n10_cached_projected_ope",
        source_artifact_sha256="", remote_manifest_sha256=N10_MANIFEST_SHA256_20260905_V1,
    ))
    sort!(rows; by=row -> row.nm)
    [row.nm for row in rows] == collect(5:10) || error("input N coverage mismatch")
    all(row -> row.flavours == 4, rows) || error("six-flavour input is forbidden")
    return rows
end

const OBSERVABLES_20260905_V1 = (
    ("delta_phi", "dimension"), ("delta_s", "dimension"),
    ("delta_t", "dimension"), ("delta_j", "dimension"),
    ("delta_stress", "dimension"), ("delta_tprime", "dimension"),
    ("f_s_projected", "projected_ope"), ("f_j_projected", "projected_ope"),
    ("f_t_projected", "projected_ope"), ("f_stress_projected", "projected_ope"),
    ("f_tprime_projected", "projected_ope"),
    ("f_s_over_f_t_projected", "projected_ope_ratio"),
)

function observable_value_20260905_v1(row, observable)
    observable == "f_s_over_f_t_projected" && return row.f_s_projected / row.f_t_projected
    return getproperty(row, Symbol(observable))
end

function fit_once_20260905_v1(ns, ys, degree)
    x = 1.0 ./ Float64.(ns)
    X = degree == 1 ? hcat(ones(length(ns)), x) : hcat(ones(length(ns)), x, x .^ 2)
    coefficients = X \ Float64.(ys)
    fitted = X * coefficients
    residuals = Float64.(ys) - fitted
    rss = sum(abs2, residuals)
    dof = length(ns) - size(X, 2)
    rmse = sqrt(rss / length(ns))
    tss = sum(abs2, Float64.(ys) .- sum(ys) / length(ys))
    r2 = tss == 0 ? (rss == 0 ? 1.0 : 0.0) : 1 - rss / tss
    intercept_se = if dof > 0
        sqrt((rss / dof) * inv(X' * X)[1, 1])
    else
        nothing
    end
    return (
        intercept=coefficients[1], coefficient_1_over_n=coefficients[2],
        coefficient_1_over_n2=degree == 2 ? coefficients[3] : nothing,
        rss=rss, rmse=rmse, max_abs_residual=maximum(abs, residuals),
        r2=r2, numerical_rank=rank(X), condition_number=cond(X),
        degrees_of_freedom=dof, intercept_standard_error=intercept_se,
        fitted=fitted,
    )
end

function make_fit_row_20260905_v1(observable, quantity_kind, fit_id, model, ns, ys;
        omitted_nm=nothing, heldout_value=nothing, full_linear_intercept=nothing)
    degree = model == "linear_1_over_n" ? 1 : 2
    fit = fit_once_20260905_v1(ns, ys, degree)
    heldout_prediction = omitted_nm === nothing ? nothing :
        fit.intercept + fit.coefficient_1_over_n / omitted_nm
    return (
        observable=observable, quantity_kind=quantity_kind, fit_id=fit_id,
        model=model, sizes=join(ns, ';'), n_points=length(ns), n_parameters=degree + 1,
        degrees_of_freedom=fit.degrees_of_freedom,
        delta_infinity=fit.intercept,
        coefficient_1_over_n=fit.coefficient_1_over_n,
        coefficient_1_over_n2=fit.coefficient_1_over_n2,
        rss=fit.rss, residual_rmse=fit.rmse,
        max_abs_residual=fit.max_abs_residual, r2=fit.r2,
        numerical_rank=fit.numerical_rank, condition_number=fit.condition_number,
        intercept_standard_error=fit.intercept_standard_error,
        omitted_nm=omitted_nm, heldout_value=heldout_value,
        heldout_prediction=heldout_prediction,
        heldout_error=omitted_nm === nothing ? nothing : heldout_prediction - heldout_value,
        intercept_shift_from_full_linear=full_linear_intercept === nothing ? nothing :
            fit.intercept - full_linear_intercept,
        uncertainty_language="deterministic_model_window_loo_sensitivity_not_statistical_error_bar",
    )
end

function fit_rows_20260905_v1(snapshot)
    all_ns = [row.nm for row in snapshot]
    rows = NamedTuple[]
    plans = (
        ("M1_N5_10", "linear_1_over_n", 5),
        ("M2_N5_10", "quadratic_1_over_n_plus_1_over_n2", 5),
        ("M1_N6_10", "linear_1_over_n", 6),
        ("M2_N6_10", "quadratic_1_over_n_plus_1_over_n2", 6),
        ("M1_N7_10", "linear_1_over_n", 7),
        ("M2_N7_10", "quadratic_1_over_n_plus_1_over_n2", 7),
    )
    for (observable, kind) in OBSERVABLES_20260905_V1
        all_ys = [observable_value_20260905_v1(row, observable) for row in snapshot]
        full_linear = fit_once_20260905_v1(all_ns, all_ys, 1).intercept
        for (fit_id, model, first_n) in plans
            mask = findall(n -> n >= first_n, all_ns)
            push!(rows, make_fit_row_20260905_v1(observable, kind, fit_id, model,
                all_ns[mask], all_ys[mask]; full_linear_intercept=full_linear))
        end
        for omitted in all_ns
            mask = findall(n -> n != omitted, all_ns)
            omitted_position = only(findall(==(omitted), all_ns))
            push!(rows, make_fit_row_20260905_v1(observable, kind,
                "M1_LOO_minus_N$omitted", "linear_1_over_n", all_ns[mask], all_ys[mask];
                omitted_nm=omitted, heldout_value=all_ys[omitted_position],
                full_linear_intercept=full_linear))
        end
    end
    return rows
end

function raw_projected_rows_20260905_v1(snapshot)
    rows = NamedTuple[]
    channels = (
        ("f_s", :f_s_raw, :f_s_projected), ("f_j", :f_j_raw, :f_j_projected),
        ("f_t", :f_t_raw, :f_t_projected),
        ("f_stress", :f_stress_raw, :f_stress_projected),
        ("f_tprime", :f_tprime_raw_candidate, :f_tprime_projected),
    )
    for row in snapshot, (quantity, raw_field, projected_field) in channels
        raw = getproperty(row, raw_field)
        projected = getproperty(row, projected_field)
        pending = raw === nothing
        difference = pending ? nothing : projected - raw
        relative = pending ? nothing : abs(difference) / max(abs(raw), abs(projected), eps())
        status = quantity == "f_tprime" ? row.tprime_raw_status :
            (row.nm <= 8 ? "same_validated_local_artifact" : row.nm == 9 ?
             "raw_legacy_local_only_projected_job93_manifest_bound" :
             "remote_validated_same_manifest_values")
        push!(rows, (
            nm=row.nm, model_id=ANALYSIS_MODEL_20260905_V1, quantity=quantity,
            raw_value=raw, projected_value=projected,
            projected_minus_raw=difference, relative_difference=relative,
            relative_difference_definition="abs_projected_minus_raw_over_max_abs_raw_abs_projected_eps",
            raw_partner=quantity == "f_tprime" ? row.f_tprime_raw_partner : nothing,
            raw_subspace_norm=quantity == "f_tprime" ? row.f_tprime_raw_subspace_norm : nothing,
            comparison_status=status,
            source_artifact=row.source_artifact,
            source_artifact_sha256=row.source_artifact_sha256,
            remote_manifest_sha256=row.remote_manifest_sha256,
        ))
    end
    return rows
end

function bootstrap_targets_20260905_v1(paths)
    parameters = Dict(row[:quantity] => row for row in read_csv_20260905_v1(paths.parameters))
    declared = Dict(row[:pair_id] => row for row in read_csv_20260905_v1(paths.declared))
    roots = read_csv_20260905_v1(paths.roots)
    root_value(rep, spin, delta) = begin
        candidates = filter(row -> row[:representation] == rep && parse(Int, row[:spin]) == spin, roots)
        isempty(candidates) && error("missing bootstrap root")
        values = parse.(Float64, getindex.(candidates, :delta))
        values[argmin(abs.(values .- delta))]
    end
    tprime_declared = parse(Float64, declared["Tprime"][:lambda19])
    return Dict(
        "delta_phi" => (target="Delta_v", value=parse(Float64, parameters["Delta_v"][:lambda19]),
            root=nothing, mode="direct_dimension", identity="external_parameter"),
        "delta_s" => (target="Delta_s", value=parse(Float64, parameters["Delta_s"][:lambda19]),
            root=nothing, mode="direct_dimension", identity="external_parameter"),
        "delta_t" => (target="Delta_t", value=parse(Float64, parameters["Delta_t"][:lambda19]),
            root=nothing, mode="direct_dimension", identity="external_parameter"),
        "delta_j" => (target="J", value=parse(Float64, declared["J"][:lambda19]),
            root=root_value("10", 1, 2.0), mode="protected_dimension", identity="protected"),
        "delta_stress" => (target="stress", value=parse(Float64, declared["stress"][:lambda19]),
            root=root_value("1", 2, 3.0), mode="protected_dimension", identity="protected"),
        "delta_tprime" => (target="Tprime", value=tprime_declared,
            root=root_value("14", 0, tprime_declared), mode="ordered_dimension_only",
            identity="ordered_non_identifying"),
        "f_s_over_f_t_projected" => (target="vvs_over_vvt",
            value=parse(Float64, parameters["vvs_over_vvt"][:lambda19]), root=nothing,
            mode="conditional_direct_magnitude_ratio",
            identity="conditional_missing_full_2pt_CG_phase_mapping"),
    )
end

function bootstrap_comparison_rows_20260905_v1(fits, targets)
    allowed_fits = Set(("M1_N5_10", "M2_N5_10", "M1_N6_10",
        "M2_N6_10", "M1_N7_10", "M2_N7_10"))
    rows = NamedTuple[]
    for fit in fits
        haskey(targets, fit.observable) || continue
        fit.fit_id in allowed_fits || continue
        target = targets[fit.observable]
        difference = fit.delta_infinity - target.value
        push!(rows, (
            analysis_layer="B_current_N5_N10_low_energy_KK_OPE",
            observable=fit.observable, fit_id=fit.fit_id,
            extrapolated_value=fit.delta_infinity,
            bootstrap_target=target.target, bootstrap_lambda19_value=target.value,
            bootstrap_root_value=target.root,
            difference=difference, relative_difference=difference / target.value,
            comparison_mode=target.mode, identity_status=target.identity,
            comparison_claim=target.identity == "ordered_non_identifying" ?
                "ordered_spectral_correspondence_only_not_operator_identification" :
                target.mode == "conditional_direct_magnitude_ratio" ?
                "conditional_magnitude_ratio_comparison_not_strict_convention_equivalence" :
                "numerical_comparison_under_named_common_quantity",
        ))
    end
    return rows
end

function comparability_rows_20260905_v1()
    rows = NamedTuple[]
    push!(rows, (
        analysis_layer="A_existing_N6_N9_generalized_spin0_3_K_supported",
        quantity="generalized_spectrum_baseline", comparison_target="bootstrap_lambda19_roots",
        comparable=true, comparison_mode="many_to_many_sector_diagnostic",
        identity_status="all_continuum_identities_ambiguous",
        scope="22_hypotheses_10_fitted_branches_11_edges_N6_N9_only",
        reason="existing validated baseline retained without recomputation; no unique continuum operator identity",
    ))
    dimension_specs = (
        ("delta_phi", "bootstrap_Delta_v", "direct_dimension", "external_parameter"),
        ("delta_s", "bootstrap_Delta_s", "direct_dimension", "external_parameter"),
        ("delta_t", "bootstrap_Delta_t", "direct_dimension", "external_parameter"),
        ("delta_j", "bootstrap_protected_J", "protected_dimension", "protected"),
        ("delta_stress", "bootstrap_protected_stress", "protected_dimension", "protected"),
        ("delta_tprime", "declared_Tprime_root", "ordered_dimension_only", "ordered_non_identifying"),
    )
    for (quantity, target, mode, identity) in dimension_specs
        push!(rows, (
            analysis_layer="B_current_N5_N10_low_energy_KK_OPE", quantity=quantity,
            comparison_target=target, comparable=true, comparison_mode=mode,
            identity_status=identity, scope="six_low_energy_quantities_only_not_N10_full_spectrum_census",
            reason=quantity == "delta_tprime" ?
                "declared spectral-order correspondence retained without unique identity claim" :
                "same named scaling dimension with stated protection or external-field status",
        ))
    end
    for quantity in ("f_s_projected", "f_j_projected", "f_t_projected",
            "f_stress_projected", "f_tprime_projected")
        push!(rows, (
            analysis_layer="B_current_N5_N10_low_energy_KK_OPE", quantity=quantity,
            comparison_target="bootstrap_lambda_eff", comparable=false,
            comparison_mode="forbidden_direct_comparison",
            identity_status="different_observable_or_normalization_role",
            scope="phi_phi_projected_OPE_only",
            reason="projected phi-phi OPE coefficient is not the bootstrap root lambda_eff field",
        ))
    end
    push!(rows, (
        analysis_layer="B_current_N5_N10_low_energy_KK_OPE",
        quantity="f_s_over_f_t_projected", comparison_target="bootstrap_vvs_over_vvt",
        comparable=true, comparison_mode="conditional_direct_magnitude_ratio",
        identity_status="conditional_missing_full_2pt_CG_phase_mapping", scope="phi_phi_OPE_ratio",
        reason="magnitude ratio has matching channel labels but lacks a complete 2pt CG and phase convention map",
    ))
    push!(rows, (
        analysis_layer="B_current_N5_N10_low_energy_KK_OPE",
        quantity="N6_N8_V_over_U_sensitivity", comparison_target="local_mirrored_scan_results",
        comparable=false, comparison_mode="unavailable_not_fabricated",
        identity_status="remote_results_not_available_in_local_workspace",
        scope="declared_remote_N6_N8_holdout_scan_only",
        reason="local workspace contains launch sources but no mirrored /nfs holdout result files",
    ))
    return rows
end

function baseline_counts_20260905_v1(paths)
    hypotheses = read_csv_20260905_v1(joinpath(paths.baseline, "trajectory_hypotheses.csv"))
    continuum = read_csv_20260905_v1(joinpath(paths.baseline, "continuum_estimate_summary.csv"))
    edges = read_csv_20260905_v1(joinpath(paths.baseline, "continuum_bootstrap_edges.csv"))
    length(hypotheses) == 22 || error("generalized baseline hypothesis count changed")
    length(continuum) == 10 || error("generalized baseline fitted-branch count changed")
    length(edges) == 11 || error("generalized baseline edge count changed")
    all(row -> row[:continuum_identity_status] == "ambiguous", continuum) ||
        error("generalized baseline identity status changed")
    all(row -> row[:identity_status] == "not_identified", edges) ||
        error("generalized baseline edge identity status changed")
    return (hypotheses=22, fitted_branches=10, edges=11)
end

function provenance_rows_20260905_v1(paths)
    files = [
        ("N5_projected_OPE", paths.projected[5]), ("N6_projected_OPE", paths.projected[6]),
        ("N7_projected_OPE", paths.projected[7]), ("N8_projected_OPE", paths.projected[8]),
        ("N9_raw_leading_OPE", paths.n9), ("bootstrap_parameters", paths.parameters),
        ("bootstrap_roots", paths.roots), ("bootstrap_declared_pairs", paths.declared),
        ("N6_N8_VU_spectrum_scan_source", joinpath(paths.analysis, "slurm_so5_dqcp_vu_lowN_array.sh")),
        ("N6_N8_VU_OPE_scan_source", joinpath(paths.analysis, "slurm_so5_dqcp_vu_lowN_ope_array.sh")),
        ("baseline_summary", joinpath(paths.baseline, "summary.json")),
        ("baseline_hypotheses", joinpath(paths.baseline, "trajectory_hypotheses.csv")),
        ("baseline_continuum", joinpath(paths.baseline, "continuum_estimate_summary.csv")),
        ("baseline_edges", joinpath(paths.baseline, "continuum_bootstrap_edges.csv")),
        ("analysis_script", @__FILE__),
    ]
    rows = NamedTuple[]
    for (role, path) in files
        isfile(path) || error("missing source: $path")
        push!(rows, (
            contract=ANALYSIS_CONTRACT_20260905_V1, source_role=role,
            source_type="local_read_only_file",
            path=replace(relpath(path, paths.project), '\\' => '/'),
            sha256=sha256_file_20260905_v1(path),
            release_status="CONDITIONAL",
            note=startswith(role, "baseline_") ?
                "existing_N6_N9_generalized_spin0_3_baseline_not_recomputed" :
                "input_snapshotted_or_schema_checked",
        ))
    end
    for (role, digest) in (("N9_validated_remote_manifest", N9_MANIFEST_SHA256_20260905_V1),
            ("N10_validated_remote_manifest", N10_MANIFEST_SHA256_20260905_V1))
        push!(rows, (
            contract=ANALYSIS_CONTRACT_20260905_V1, source_role=role,
            source_type="provided_validated_manifest_digest", path="remote_manifest_not_downloaded",
            sha256=digest, release_status="CONDITIONAL",
            note="authoritative_digest_supplied_for_current_analysis",
        ))
    end
    return rows
end

function report_text_20260905_v1(fits, snapshot, baseline)
    canonical = Dict(row.observable => row for row in fits if row.fit_id == "M1_N7_10")
    lines = String[
        "# DQCP N=5--10 low-energy KK/OPE extrapolation",
        "",
        "**Release status: CONDITIONAL.**",
        "",
        "This is a deterministic finite-size sensitivity analysis for the four-flavour SO(5) DQCP. It is not a six-flavour O(5) analysis and does not provide statistical confidence intervals.",
        "",
        "## Scope separation",
        "",
        "- **A: existing N=6--9 generalized spectrum baseline.** The read-only baseline contains $(baseline.hypotheses) hypotheses $(baseline.fitted_branches) fitted branches and $(baseline.edges) continuum--bootstrap edges across spin 0--3. Every continuum identity remains ambiguous; it is not recomputed here.",
        "- **B: current N=5--10 low-energy update.** Only phi S T J stress and the projected Tprime branch plus projected phi-phi OPE coefficients are updated through N=10. This is not an N=10 full-spectrum KK census.",
        "",
        "## Linear late-window N=7--10 intercepts",
        "",
        "| quantity | extrapolated value | RMSE |",
        "|---|---:|---:|",
    ]
    for (observable, _) in OBSERVABLES_20260905_V1
        row = canonical[observable]
        push!(lines, "| $observable | $(row.delta_infinity) | $(row.residual_rmse) |")
    end
    append!(lines, [
        "",
        "All full-window linear/quadratic fits late-window N=6--10 and N=7--10 fits and linear leave-one-out diagnostics are retained in `fits.csv`. Differences between these fits are model/window sensitivity not statistical error bars.",
        "No confidence interval is reported. Fit spread is only a non-statistical ansatz/window/LOO diagnostic.",
        "",
        "The local workspace contains the N=6--8 V/U holdout launch sources but no mirrored scan results. The current remote location `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/vu_lowN_holdout` is unavailable to this local analysis; no sensitivity values are invented from that path.",
        "",
        "## Raw/projected and bootstrap interpretation",
        "",
        "Leading S J T and stress raw/projected values are paired at every N. For N=9 the local legacy table is raw-only; projected values come from the validated job93 manifest and are not reinterpreted from the local table. The listed scaling dimensions are anchor-energy summaries rather than projected-H expectation values.",
        "",
        "Tprime is a projected subspace quantity: N=5--8 and N=10 retain candidate partner and raw subspace hypot diagnostics. That hypot is neither a single-state OPE coefficient nor a sum. The N=9 raw Tprime entry is explicitly pending and is never inferred.",
        "",
        "In `raw_vs_projected.csv` the relative difference is `abs(projected-raw)/max(abs(raw),abs(projected),eps())`; it is not `projected/raw-1`.",
        "",
        "Only the projected magnitude ratio fS/fT receives a conditional direct comparison with bootstrap `vvs_over_vvt`; a strict same-convention claim is unavailable without the complete 2pt CG and phase mapping. Individual projected phi-phi OPE coefficients and the Tprime raw hypot are never compared with bootstrap `lambda_eff`. Tprime dimension is compared with the pre-declared ordered root only as an ordered spectral correspondence and not as a unique operator identification.",
        "",
        "The protected sequences give N=10 DeltaJ=$(snapshot[end].delta_j) and DeltaStress=$(snapshot[end].delta_stress).",
    ])
    return join(lines, '\n') * "\n"
end

function validation_rows_20260905_v1(snapshot, fits, rawrows, comparisons, matrix, baseline)
    pending = filter(row -> row.comparison_status == "pending_no_raw_tprime_artifact_do_not_infer", rawrows)
    improper = filter(row -> row.comparison_target == "bootstrap_lambda_eff" && row.comparable, matrix)
    gates = [
        ("four_flavour_model_only", all(row -> row.flavours == 4, snapshot), "N5 through N10 all nf=4"),
        ("snapshot_exact_N5_N10", [row.nm for row in snapshot] == collect(5:10), "six ordered input rows"),
        ("N9_regression_values", snapshot[5].delta_tprime == 4.3629392455871745 &&
            snapshot[5].f_tprime_projected == 0.056495829285654574, "provided N9 projected Tprime values"),
        ("N10_regression_values", snapshot[6].delta_phi == 0.5852195871960676 &&
            snapshot[6].delta_tprime == 4.350846783410349 &&
            snapshot[6].f_tprime_projected == 0.06026878699905127, "provided N10 spectrum and OPE values"),
        ("fit_row_count", length(fits) == 144, "12 observables times 12 fit diagnostics"),
        ("fit_values_finite", all(row -> isfinite(row.delta_infinity) && isfinite(row.condition_number), fits), "all fits finite"),
        ("raw_projected_row_count", length(rawrows) == 30, "six sizes times five OPE channels"),
        ("N9_Tprime_raw_pending_exact", length(pending) == 1 && only(pending).nm == 9 &&
            only(pending).quantity == "f_tprime" && only(pending).raw_value === nothing,
            "no N9 raw Tprime assumption"),
        ("bootstrap_comparison_row_count", length(comparisons) == 42, "seven quantities times six non-LOO fits"),
        ("no_lambda_eff_miscomparison", isempty(improper) &&
            all(row -> !(row.bootstrap_target == "lambda_eff"), comparisons),
            "individual phi-phi OPE coefficients excluded from lambda_eff comparison"),
        ("two_analysis_layers", Set(row.analysis_layer for row in matrix) ==
            Set(("A_existing_N6_N9_generalized_spin0_3_K_supported", "B_current_N5_N10_low_energy_KK_OPE")),
            "generalized baseline separated from low-energy update"),
        ("baseline_counts_and_identity", baseline == (hypotheses=22, fitted_branches=10, edges=11),
            "22 hypotheses 10 fitted branches 11 edges all identity ambiguous or not identified"),
        ("remote_manifest_digests", length(N9_MANIFEST_SHA256_20260905_V1) == 64 &&
            length(N10_MANIFEST_SHA256_20260905_V1) == 64, "provided N9 and N10 manifest anchors"),
        ("release_status_conditional", true,
            "anchor-energy and convention limitations require CONDITIONAL release"),
    ]
    all(gate[2] for gate in gates) || error("analysis validation gate failed")
    return [(gate=gate, passed=passed, detail=detail) for (gate, passed, detail) in gates]
end

function run_analysis_20260905_v1(outdir)
    ispath(outdir) && error("refuse existing output path: $outdir")
    paths = source_paths_20260905_v1()
    baseline = baseline_counts_20260905_v1(paths)
    snapshot = input_snapshot_20260905_v1(paths)
    fits = fit_rows_20260905_v1(snapshot)
    rawrows = raw_projected_rows_20260905_v1(snapshot)
    targets = bootstrap_targets_20260905_v1(paths)
    comparisons = bootstrap_comparison_rows_20260905_v1(fits, targets)
    matrix = comparability_rows_20260905_v1()
    provenance = provenance_rows_20260905_v1(paths)
    validation = validation_rows_20260905_v1(snapshot, fits, rawrows, comparisons, matrix, baseline)
    mkpath(outdir)
    write_csv_20260905_v1(joinpath(outdir, "input_snapshot.csv"), snapshot)
    write_csv_20260905_v1(joinpath(outdir, "fits.csv"), fits)
    write_csv_20260905_v1(joinpath(outdir, "raw_vs_projected.csv"), rawrows)
    write_csv_20260905_v1(joinpath(outdir, "bootstrap_comparison.csv"), comparisons)
    write_csv_20260905_v1(joinpath(outdir, "comparability_matrix.csv"), matrix)
    write_csv_20260905_v1(joinpath(outdir, "provenance.csv"), provenance)
    write_csv_20260905_v1(joinpath(outdir, "validation.csv"), validation)
    open(joinpath(outdir, "report.md"), "w") do io
        write(io, report_text_20260905_v1(fits, snapshot, baseline))
    end
    open(joinpath(outdir, "sha256.txt"), "w") do io
        for name in OUTPUT_NAMES_20260905_V1
            println(io, sha256_file_20260905_v1(joinpath(outdir, name)), "  ", name)
        end
    end
    return (snapshot=snapshot, fits=fits, rawrows=rawrows,
        comparisons=comparisons, matrix=matrix, validation=validation, outdir=outdir)
end

function main_20260905_v1(args=ARGS)
    default_out = joinpath(@__DIR__, "results", "dqcp_kk_n5_n10_extrapolation_20260905_v1")
    outdir = default_out
    for arg in args
        startswith(arg, "--outdir=") || error("unknown argument: $arg")
        outdir = abspath(split(arg, '='; limit=2)[2])
    end
    result = run_analysis_20260905_v1(outdir)
    println("VALID $(ANALYSIS_CONTRACT_20260905_V1) rows=$(length(result.fits)) outdir=$outdir")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main_20260905_v1()
