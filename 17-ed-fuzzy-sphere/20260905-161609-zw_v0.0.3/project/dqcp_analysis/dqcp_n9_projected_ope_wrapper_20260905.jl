#!/usr/bin/env julia

# One-pass N=9 DQCP projected OPE.  run(...; return_context=true) performs the
# six-sector diagonalization once; every projection and contraction below
# reuses that in-memory context.  Only the required phi00 sector is then
# diagonalized once, exactly as in the validated baseline workflow.

include(joinpath(@__DIR__, "..", "dqcp_k_projection", "dqcp_projected_ope.jl"))
using Serialization

function read_csv_rows_n9_20260905(path)
    lines = readlines(path)
    length(lines) >= 2 || error("empty CSV: $path")
    names = Symbol.(split(lines[1], ','))
    return [begin
        values = split(line, ','; keepempty=true)
        length(values) == length(names) || error("malformed CSV: $path")
        Dict(names .=> values)
    end for line in lines[2:end]]
end

function atomic_write_n9_20260905(writer, path)
    ispath(path) && error("refusing to overwrite N9 output: $path")
    temporary, io = mktemp(dirname(path); cleanup=false)
    try
        writer(io); flush(io); close(io)
        mv(temporary, path; force=false)
    catch
        isopen(io) && close(io)
        ispath(temporary) && rm(temporary; force=true)
        rethrow()
    end
end

function atomic_rows_n9_20260905(path, rows)
    isempty(rows) && error("cannot write empty N9 table")
    columns = propertynames(first(rows))
    atomic_write_n9_20260905(path) do io
        println(io, join(columns, ','))
        for row in rows
            println(io, join((getproperty(row, column) for column in columns), ','))
        end
    end
end

relative_agreement_n9_20260905(a, b) = abs(a - b) / max(abs(a), abs(b), 1.0)

function signed_modes_n9_20260905(projection, materialized)
    return [(
        mode_index=mode.index, energy=mode.energy,
        energy_variance=mode.energy_variance, k2=mode.k2,
        dominant_raw_index=mode.dominant_raw_index,
        dominant_raw_weight=mode.dominant_raw_weight,
        raw_state_indices=[level.index for level in projection.scalar_levels],
        coefficients=ComplexF64.(materialized[index].coefficients),
    ) for (index, mode) in enumerate(projection.projected)]
end

function n9_transform_audit_20260905(
    context, operators, phi00, vacuum_k, singlet_k, phi_k, tensor_k, tprime_k,
)
    singlet_levels = context.projections.singlet.scalar_levels
    phi_levels = context.projections.phi.scalar_levels
    tensor_levels = context.projections.tensor.scalar_levels
    even_amplitudes = ComplexF64[
        phi00.state' * operators.even_to_phi00 * level.state for level in singlet_levels
    ]
    normalization_direct = phi00.state' * operators.even_to_phi00 * vacuum_k.state
    singlet_direct = phi00.state' * operators.even_to_phi00 * singlet_k.state
    normalization_transformed = sum(vacuum_k.coefficients .* even_amplitudes)
    singlet_transformed = sum(singlet_k.coefficients .* even_amplitudes)
    current = context.anchors.current
    current_amplitudes = ComplexF64[
        level.state' * operators.current_to_phi * current.state for level in phi_levels
    ]
    current_direct = phi_k.state' * operators.current_to_phi * current.state
    current_transformed = sum(conj.(phi_k.coefficients) .* current_amplitudes)
    tensor_matrix = Matrix{ComplexF64}(undef, length(phi_levels), length(tensor_levels))
    for i in eachindex(phi_levels), j in eachindex(tensor_levels)
        tensor_matrix[i, j] = phi_levels[i].state' * operators.tensor_to_phi * tensor_levels[j].state
    end
    tensor_direct = phi_k.state' * operators.tensor_to_phi * tensor_k.state
    tprime_direct = phi_k.state' * operators.tensor_to_phi * tprime_k.state
    tensor_transformed = phi_k.coefficients' * tensor_matrix * tensor_k.coefficients
    tprime_transformed = phi_k.coefficients' * tensor_matrix * tprime_k.coefficients
    errors = (
        normalization=relative_agreement_n9_20260905(normalization_direct, normalization_transformed),
        singlet=relative_agreement_n9_20260905(singlet_direct, singlet_transformed),
        current=relative_agreement_n9_20260905(current_direct, current_transformed),
        tensor=relative_agreement_n9_20260905(tensor_direct, tensor_transformed),
        tprime=relative_agreement_n9_20260905(tprime_direct, tprime_transformed),
    )
    maximum(values(errors)) <= 1e-10 || error("N9 direct/coefficient-transformed contraction gate failed")
    return (
        errors=errors, normalization_direct=normalization_direct,
        singlet_direct=singlet_direct, current_direct=current_direct,
        tensor_direct=tensor_direct, tprime_direct=tprime_direct,
    )
end

function write_n9_sensitivity_20260905(outdir)
    k2_rows = read_csv_rows_n9_20260905(joinpath(outdir, "k2_spectrum.csv"))
    summary = only(read_csv_rows_n9_20260905(joinpath(outdir, "summary.csv")))
    primary_counts = Dict("singlet_1" => 2, "vector_5" => 1, "tensor_14" => 1)
    closure_fields = Dict(
        "singlet_1" => :closure_margin_singlet,
        "vector_5" => :closure_margin_vector,
        "tensor_14" => :closure_margin_tensor,
    )
    diagnostics = NamedTuple[]
    for channel in ("singlet_1", "vector_5", "tensor_14")
        values = sort([parse(Float64, item[:k2]) for item in k2_rows if item[:channel] == channel])
        isempty(values) && error("missing K2 rows for $channel")
        counts = [count(value -> value <= threshold, values) for threshold in (0.125, 0.25, 0.5)]
        closure_margin = parse(Float64, summary[closure_fields[channel]])
        closure_margin > 0 || error("nonpositive retained-window closure for $channel")
        for (threshold, count_below) in zip((0.125, 0.25, 0.5), counts)
            push!(diagnostics, (
                model_id=MODEL_ID, nm=9, channel=channel, threshold=threshold,
                count_below=count_below, required_primary_count=primary_counts[channel],
                baseline=threshold == 0.25,
                threshold_sensitive=length(unique(counts)) > 1,
                closure_margin=closure_margin,
                closure_status="retained_target_window_positive",
            ))
        end
    end
    atomic_rows_n9_20260905(joinpath(outdir, "k2_sensitivity.csv"), diagnostics)
end

function n9_wrapper_main_20260905(args=ARGS)
    started = time_ns()
    opt = parse_cli(args)
    opt.nm == 9 && opt.nstates == 24 && opt.target_nstates == 40 ||
        error("N9 production requires N=9, source=24, target=40")
    opt.u0 == 1.0 && opt.v0 == -0.9150 || error("wrong N9 Hamiltonian")
    opt.k2_threshold == 0.25 || error("N9 baseline K2 threshold must be 0.25")
    context = run(opt; return_context=true)
    context.use_fitted_generator || error("N9 generator fit was rejected")
    all(projection.accepted for projection in values(context.projections)) ||
        error("N9 K projection primary-count gate failed")
    workspace = context.workspace
    phi00_basis = Basis(workspace.cfs00, [-1, 1, 1, -1, 1], workspace.qnf00)
    phi00_levels, phi00_diag = diagonalize_sector(
        (tag="q00_phi00_P-_W++-_Ry+", basis=phi00_basis), workspace.h_terms,
        workspace.l2_terms, workspace.c2_terms, opt.nstates;
        eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    phi00 = pick(phi00_levels, 0, 2; index=1, label="phi(0,0)")
    all_materialized = (
        singlet=[materialize_projected_state(context.projections.singlet, i) for i in eachindex(context.projections.singlet.projected)],
        vector=[materialize_projected_state(context.projections.phi, i) for i in eachindex(context.projections.phi.projected)],
        tensor=[materialize_projected_state(context.projections.tensor, i) for i in eachindex(context.projections.tensor.projected)],
    )
    length(all_materialized.singlet) >= 2 && length(all_materialized.vector) >= 1 &&
        length(all_materialized.tensor) >= 2 || error("N9 projected mode counts are insufficient")
    vacuum_k, singlet_k = all_materialized.singlet[1:2]
    phi_k = all_materialized.vector[1]
    tensor_k, tprime_k = all_materialized.tensor[1:2]
    diagnostics = (
        projection_diagnostics(context.projections.singlet),
        projection_diagnostics(context.projections.phi),
        projection_diagnostics(context.projections.tensor),
    )
    operators = density_ope_operators(context, phi00_basis, opt.nm)
    anchors = context.anchors
    raw_ope = measure_standard_ope(
        operators, phi00, anchors.vacuum, anchors.singlet, anchors.phi,
        anchors.current, anchors.tensor, anchors.stress,
    )
    projected_ope = measure_standard_ope(
        operators, phi00, vacuum_k, singlet_k, phi_k, anchors.current,
        tensor_k, anchors.stress,
    )
    tprime = tprime_measurements(
        context, operators, anchors.phi, phi_k, raw_ope, projected_ope, tprime_k,
    )
    transform = n9_transform_audit_20260905(
        context, operators, phi00, vacuum_k, singlet_k, phi_k, tensor_k, tprime_k,
    )
    selected_states = (vacuum_k, singlet_k, phi_k, tensor_k, tprime_k)
    max_norm = maximum(abs(state.state_norm_before - 1) for state in selected_states)
    max_phase = maximum(state.phase_imaginary_fraction for state in selected_states)
    max_orth = maximum(row.orthogonality_error for row in diagnostics)
    max_subspace = maximum(row.k2_subspace_residual for row in diagnostics)
    max_transform = maximum(values(transform.errors))
    max_conjugacy = max(raw_ope.conjugacy_error, projected_ope.conjugacy_error, tprime.forward_backward_error)
    max_norm <= 1e-10 && max_phase <= 1e-10 && max_orth <= 1e-10 &&
        max_subspace <= 1e-10 && max_transform <= 1e-10 && max_conjugacy <= 1e-8 ||
        error("N9 projection/OPE audit gate failed")
    artifact = (
        schema_version=1, model_id=MODEL_ID, nm=9,
        scalar_wigner_eckart_factor=3.0,
        channels=(
            singlet=signed_modes_n9_20260905(context.projections.singlet, all_materialized.singlet),
            vector=signed_modes_n9_20260905(context.projections.phi, all_materialized.vector),
            tensor=signed_modes_n9_20260905(context.projections.tensor, all_materialized.tensor),
        ),
        phase_semantics="signed complex coefficients after one global materialization phase; never abs2-only",
    )
    atomic_write_n9_20260905(joinpath(opt.outdir, "projection_coefficients.jls")) do io
        serialize(io, artifact)
    end
    write_n9_sensitivity_20260905(opt.outdir)
    alpha = context.summary.alpha_current
    row = (
        model_id=MODEL_ID, nm=9, u0=opt.u0, v0=opt.v0,
        nstates=opt.nstates, target_nstates=opt.target_nstates,
        k2_threshold=opt.k2_threshold, selected_generator=context.selected_generator,
        delta_phi=context.summary.delta_phi, delta_s=context.summary.delta_s,
        delta_t=context.summary.delta_t, delta_j=context.summary.delta_current,
        delta_stress=context.summary.delta_stress,
        f_phi_phi_s_raw=raw_ope.forward.s, f_phi_phi_s_projected=projected_ope.forward.s,
        f_phi_phi_j_raw=raw_ope.forward.j, f_phi_phi_j_projected=projected_ope.forward.j,
        f_phi_phi_t_raw=raw_ope.forward.t, f_phi_phi_t_projected=projected_ope.forward.t,
        f_phi_phi_stress_raw=raw_ope.forward.stress,
        f_phi_phi_stress_projected=projected_ope.forward.stress,
        f_phi_phi_s_projected_back=projected_ope.backward.s,
        f_phi_phi_j_projected_back=projected_ope.backward.j,
        f_phi_phi_t_projected_back=projected_ope.backward.t,
        f_phi_phi_stress_projected_back=projected_ope.backward.stress,
        delta_tprime_projected=alpha * (tprime_k.energy - anchors.vacuum.energy),
        k2_tprime_projected=tprime_k.k2,
        energy_variance_tprime_projected=tprime_k.energy_variance,
        f_phi_phi_tprime_raw_candidate=tprime.f_raw_candidate,
        f_phi_phi_tprime_raw_partner=tprime.f_raw_partner,
        f_phi_phi_tprime_raw_subspace_norm=tprime.f_raw_subspace_norm,
        f_phi_phi_tprime_projected=tprime.f_projected,
        f_phi_phi_tprime_projected_back=tprime.f_projected_back,
        tprime_raw_candidate_index=tprime.raw_candidate_index,
        tprime_raw_partner_index=tprime.raw_partner_index,
        tprime_dominant_raw_weight=tprime_k.dominant_raw_weight,
        tprime_transform_relative_error=transform.errors.tprime,
        max_projection_norm_error=max_norm,
        max_projection_phase_imaginary_fraction=max_phase,
        max_projection_orthogonality_error=max_orth,
        max_k2_subspace_residual=max_subspace,
        raw_ope_conjugacy_error=raw_ope.conjugacy_error,
        projected_ope_conjugacy_error=projected_ope.conjugacy_error,
        max_ope_conjugacy_error=max_conjugacy,
        density_normalization_raw=abs(raw_ope.normalization),
        density_normalization_projected=abs(projected_ope.normalization),
        signed_normalization_real=real(transform.normalization_direct),
        signed_normalization_imag=imag(transform.normalization_direct),
        signed_s_amplitude_real=real(transform.singlet_direct),
        signed_s_amplitude_imag=imag(transform.singlet_direct),
        signed_j_amplitude_real=real(transform.current_direct),
        signed_j_amplitude_imag=imag(transform.current_direct),
        signed_t_amplitude_real=real(transform.tensor_direct),
        signed_t_amplitude_imag=imag(transform.tensor_direct),
        signed_tprime_amplitude_real=real(transform.tprime_direct),
        signed_tprime_amplitude_imag=imag(transform.tprime_direct),
        max_direct_transform_relative_error=max_transform,
        max_h_residual=max(context.summary.max_h_residual, phi00_diag.max_h_residual),
        normalization="paper_unit_2pt", status="dqcp_projected_ope_validated",
        compute_seconds=(time_ns() - started) / 1e9,
    )
    atomic_rows_n9_20260905(joinpath(opt.outdir, "projected_ope.csv"), [row])
    println("N9 one-pass projected OPE and signed transform audit validated")
    return row
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && n9_wrapper_main_20260905()
