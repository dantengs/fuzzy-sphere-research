#!/usr/bin/env julia

# SO(5) DQCP OPE coefficients evaluated on the actual in-memory K-projected
# states.  This file intentionally includes the DQCP K implementation so that
# complex projection phases never have to be reconstructed from |c_i|^2 CSVs.

include(joinpath(@__DIR__, "dqcp_k_projection.jl"))

const DQCP_TAUZ = [1.0 0.0; 0.0 -1.0]
const DQCP_ID2 = Matrix{Float64}(I, 2, 2)
const DQCP_GAMMA2 = real.(kron(DQCP_ID2, DQCP_TAUZ))

function materialize_projected_state(projection, mode_index)
    1 <= mode_index <= length(projection.projected) || error(
        "Projected mode $mode_index is unavailable; kept=$(length(projection.projected))",
    )
    mode = projection.projected[mode_index]
    coefficients_complex = ComplexF64.(mode.coefficients)
    coefficients, imaginary_fraction = phase_fixed_real(coefficients_complex)
    imaginary_fraction <= 1e-10 || error(
        "Projected coefficients cannot be made real: imaginary fraction=$imaginary_fraction",
    )
    length(coefficients) == length(projection.scalar_levels) || error(
        "Projection coefficient count does not match the scalar basis",
    )
    state = zeros(Float64, length(first(projection.scalar_levels).state))
    for (coefficient, level) in zip(coefficients, projection.scalar_levels)
        state .+= coefficient .* level.state
    end
    state_norm = norm(state)
    abs(state_norm - 1) <= 1e-10 || error(
        "Projected state norm $state_norm differs from one",
    )
    state ./= state_norm
    coefficients ./= state_norm
    return merge(mode, (
        state=state,
        coefficients=coefficients,
        state_norm_before=state_norm,
        phase_imaginary_fraction=imaginary_fraction,
    ))
end

function projection_diagnostics(projection)
    coefficients = hcat((ComplexF64.(row.coefficients) for row in projection.projected)...)
    orthogonality_error = norm(coefficients' * coefficients - I)
    projector = ComplexF64.(projection.retained_projector)
    k2 = ComplexF64.(projection.k2_matrix)
    subspace_residuals = [begin
        image = k2 * coefficients[:, index]
        norm((I - projector) * image) / max(norm(image), 1.0)
    end for index in axes(coefficients, 2)]
    return (
        orthogonality_error=orthogonality_error,
        k2_subspace_residual=maximum(subspace_residuals; init=0.0),
    )
end

function density_ope_operators(context, phi00_basis, nm)
    density = GetDensityObs(nm, NF_DQCP, DQCP_GAMMA2)
    n00_terms = SimplifyTerms(GetComponent(density, 0.0, 0.0))
    n10_terms = SimplifyTerms(GetComponent(density, 1.0, 0.0))
    n20_terms = SimplifyTerms(GetComponent(density, 2.0, 0.0))
    sectors = context.workspace.sectors
    return (
        even_to_phi00=Operator(
            sectors.singlet_source.basis, phi00_basis, n00_terms; red_q=1,
        ),
        phi00_to_even=Operator(
            phi00_basis, sectors.singlet_source.basis, n00_terms; red_q=1,
        ),
        stress_to_phi00=Operator(
            sectors.singlet_source.basis, phi00_basis, n20_terms; red_q=1,
        ),
        phi00_to_stress=Operator(
            phi00_basis, sectors.singlet_source.basis, n20_terms; red_q=1,
        ),
        tensor_to_phi=Operator(
            sectors.tensor_source.basis, sectors.phi_source.basis, n00_terms; red_q=1,
        ),
        phi_to_tensor=Operator(
            sectors.phi_source.basis, sectors.tensor_source.basis, n00_terms; red_q=1,
        ),
        current_to_phi=Operator(
            sectors.tensor_target.basis, sectors.phi_source.basis, n10_terms; red_q=1,
        ),
        phi_to_current=Operator(
            sectors.phi_source.basis, sectors.tensor_target.basis, n10_terms; red_q=1,
        ),
    )
end

function measure_standard_ope(
    operators, phi00, vacuum, singlet, phi, current, tensor, stress,
)
    normalization = phi00.state' * operators.even_to_phi00 * vacuum.state
    normalization_back = vacuum.state' * operators.phi00_to_even * phi00.state
    abs(normalization) > 1e-12 || error("Forward density normalization vanished")
    abs(normalization_back) > 1e-12 || error("Backward density normalization vanished")
    forward = (
        s=abs(phi00.state' * operators.even_to_phi00 * singlet.state / normalization),
        j=sqrt(3) * abs(phi.state' * operators.current_to_phi * current.state / normalization),
        t=sqrt(2) * abs(phi.state' * operators.tensor_to_phi * tensor.state / normalization),
        stress=sqrt(15 / 8) * abs(
            phi00.state' * operators.stress_to_phi00 * stress.state / normalization
        ),
    )
    backward = (
        s=abs(singlet.state' * operators.phi00_to_even * phi00.state / normalization_back),
        j=sqrt(3) * abs(current.state' * operators.phi_to_current * phi.state / normalization_back),
        t=sqrt(2) * abs(tensor.state' * operators.phi_to_tensor * phi.state / normalization_back),
        stress=sqrt(15 / 8) * abs(
            stress.state' * operators.phi00_to_stress * phi00.state / normalization_back
        ),
    )
    conjugacy_error = maximum((
        abs(abs(normalization) - abs(normalization_back)),
        abs(forward.s - backward.s),
        abs(forward.j - backward.j),
        abs(forward.t - backward.t),
        abs(forward.stress - backward.stress),
    ))
    return (
        forward=forward,
        backward=backward,
        normalization=normalization,
        normalization_back=normalization_back,
        conjugacy_error=conjugacy_error,
    )
end

function tprime_measurements(
    context, operators, raw_phi, projected_phi, raw_ope, projected_ope,
    projected_tprime,
)
    scalars = context.projections.tensor.scalar_levels
    length(scalars) >= 3 || error("Need at least three tensor scalars for Tprime")
    raw_amplitudes = ComplexF64[
        projected_phi.state' * operators.tensor_to_phi * level.state
        for level in scalars
    ]
    transformed_amplitude = sum(projected_tprime.coefficients .* raw_amplitudes)
    direct_amplitude = projected_phi.state' * operators.tensor_to_phi * projected_tprime.state
    transform_relative_error = abs(direct_amplitude - transformed_amplitude) /
        max(abs(direct_amplitude), abs(transformed_amplitude), 1.0)

    backward_amplitude = projected_tprime.state' *
        operators.phi_to_tensor * projected_phi.state
    f_projected = sqrt(2) * abs(direct_amplitude / projected_ope.normalization)
    f_projected_back = sqrt(2) * abs(
        backward_amplitude / projected_ope.normalization_back,
    )

    raw_reference_amplitudes = ComplexF64[
        raw_phi.state' * operators.tensor_to_phi * level.state for level in scalars
    ]
    order = sortperm(abs2.(projected_tprime.coefficients); rev=true)
    raw_candidate_index = order[1]
    raw_partner_index = order[2]
    f_raw_candidate = sqrt(2) * abs(
        raw_reference_amplitudes[raw_candidate_index] / raw_ope.normalization,
    )
    f_raw_partner = sqrt(2) * abs(
        raw_reference_amplitudes[raw_partner_index] / raw_ope.normalization,
    )
    f_raw_subspace_norm = hypot(f_raw_candidate, f_raw_partner)
    return (
        f_projected=f_projected,
        f_projected_back=f_projected_back,
        f_raw_candidate=f_raw_candidate,
        f_raw_partner=f_raw_partner,
        f_raw_subspace_norm=f_raw_subspace_norm,
        raw_candidate_index=raw_candidate_index,
        raw_partner_index=raw_partner_index,
        transform_relative_error=transform_relative_error,
        forward_backward_error=abs(f_projected - f_projected_back),
    )
end

function compute_projected_ope(opt)
    started = time_ns()
    opt.nm >= 5 || error("Projected OPE production requires registered N>=5 tuning")
    context = run(opt; return_context=true)
    context.use_fitted_generator || error(
        "DQCP generator fit was rejected; refusing projected OPE production",
    )
    all(projection.accepted for projection in values(context.projections)) || error(
        "At least one K projection failed its primary-count gate",
    )

    workspace = context.workspace
    phi00_basis = Basis(
        workspace.cfs00, [-1, 1, 1, -1, 1], workspace.qnf00,
    )
    phi00_sector = (tag="q00_phi00_P-_W++-_Ry+", basis=phi00_basis)
    phi00_levels, phi00_diag = diagonalize_sector(
        phi00_sector, workspace.h_terms, workspace.l2_terms, workspace.c2_terms,
        opt.nstates; eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    phi00 = pick(phi00_levels, 0, 2; index=1, label="phi(0,0)")

    vacuum_k = materialize_projected_state(context.projections.singlet, 1)
    singlet_k = materialize_projected_state(context.projections.singlet, 2)
    phi_k = materialize_projected_state(context.projections.phi, 1)
    tensor_k = materialize_projected_state(context.projections.tensor, 1)
    tprime_k = materialize_projected_state(context.projections.tensor, 2)
    projection_diagnostics_all = (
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
        operators, phi00, vacuum_k, singlet_k, phi_k,
        anchors.current, tensor_k, anchors.stress,
    )
    tprime = tprime_measurements(
        context, operators, anchors.phi, phi_k, raw_ope, projected_ope, tprime_k,
    )

    max_projection_norm_error = maximum(abs.([
        vacuum_k.state_norm_before, singlet_k.state_norm_before,
        phi_k.state_norm_before, tensor_k.state_norm_before,
        tprime_k.state_norm_before,
    ] .- 1))
    max_projection_phase_imaginary_fraction = maximum([
        vacuum_k.phase_imaginary_fraction, singlet_k.phase_imaginary_fraction,
        phi_k.phase_imaginary_fraction, tensor_k.phase_imaginary_fraction,
        tprime_k.phase_imaginary_fraction,
    ])
    max_projection_orthogonality_error = maximum(
        row.orthogonality_error for row in projection_diagnostics_all
    )
    max_k2_subspace_residual = maximum(
        row.k2_subspace_residual for row in projection_diagnostics_all
    )
    raw_projected_leading_max_difference = maximum((
        abs(raw_ope.forward.s - projected_ope.forward.s),
        abs(raw_ope.forward.j - projected_ope.forward.j),
        abs(raw_ope.forward.t - projected_ope.forward.t),
        abs(raw_ope.forward.stress - projected_ope.forward.stress),
    ))
    max_ope_conjugacy_error = max(
        raw_ope.conjugacy_error, projected_ope.conjugacy_error,
        tprime.forward_backward_error,
    )
    max_projection_norm_error <= 1e-10 || error("Projected-state normalization gate failed")
    max_projection_phase_imaginary_fraction <= 1e-10 || error(
        "Projected-state real-phase gate failed",
    )
    max_projection_orthogonality_error <= 1e-10 || error(
        "Projected coefficient orthogonality gate failed",
    )
    max_k2_subspace_residual <= 1e-10 || error("K2 retained-subspace gate failed")
    tprime.transform_relative_error <= 1e-10 || error(
        "Direct and coefficient-transformed Tprime amplitudes disagree",
    )
    max_ope_conjugacy_error <= 1e-8 || error("Projected OPE conjugacy gate failed")

    alpha = context.summary.alpha_current
    row = (
        model_id=MODEL_ID,
        nm=opt.nm,
        u0=opt.u0,
        v0=opt.v0,
        nstates=opt.nstates,
        target_nstates=opt.target_nstates,
        k2_threshold=opt.k2_threshold,
        selected_generator=context.selected_generator,
        delta_phi=context.summary.delta_phi,
        delta_s=context.summary.delta_s,
        delta_t=context.summary.delta_t,
        delta_j=context.summary.delta_current,
        delta_stress=context.summary.delta_stress,
        f_phi_phi_s_raw=raw_ope.forward.s,
        f_phi_phi_s_projected=projected_ope.forward.s,
        f_phi_phi_j_raw=raw_ope.forward.j,
        f_phi_phi_j_projected=projected_ope.forward.j,
        f_phi_phi_t_raw=raw_ope.forward.t,
        f_phi_phi_t_projected=projected_ope.forward.t,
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
        tprime_transform_relative_error=tprime.transform_relative_error,
        overlap_vacuum_raw_projected=abs2(anchors.vacuum.state' * vacuum_k.state),
        overlap_s_raw_projected=abs2(anchors.singlet.state' * singlet_k.state),
        overlap_phi_raw_projected=abs2(anchors.phi.state' * phi_k.state),
        overlap_t_raw_projected=abs2(anchors.tensor.state' * tensor_k.state),
        max_projection_norm_error=max_projection_norm_error,
        max_projection_phase_imaginary_fraction=max_projection_phase_imaginary_fraction,
        max_projection_orthogonality_error=max_projection_orthogonality_error,
        max_k2_subspace_residual=max_k2_subspace_residual,
        raw_projected_leading_max_difference=raw_projected_leading_max_difference,
        raw_ope_conjugacy_error=raw_ope.conjugacy_error,
        projected_ope_conjugacy_error=projected_ope.conjugacy_error,
        max_ope_conjugacy_error=max_ope_conjugacy_error,
        density_normalization_raw=abs(raw_ope.normalization),
        density_normalization_projected=abs(projected_ope.normalization),
        max_h_residual=max(context.summary.max_h_residual, phi00_diag.max_h_residual),
        normalization="paper_unit_2pt",
        status="dqcp_projected_ope_validated",
        compute_seconds=(time_ns() - started) / 1e9,
    )
    return row
end

function projected_ope_main(args=ARGS)
    opt = parse_cli(args)
    row = compute_projected_ope(opt)
    output = joinpath(opt.outdir, "projected_ope.csv")
    write_rows(output, [row])
    @printf(
        "projected f(S,J,T,stress) = %.9f %.9f %.9f %.9f\n",
        row.f_phi_phi_s_projected, row.f_phi_phi_j_projected,
        row.f_phi_phi_t_projected, row.f_phi_phi_stress_projected,
    )
    @printf(
        "Tprime: Delta=%.9f K2=%.6g f=%.9f; direct/transform=%.3e\n",
        row.delta_tprime_projected, row.k2_tprime_projected,
        row.f_phi_phi_tprime_projected, row.tprime_transform_relative_error,
    )
    println("wrote $output")
    return row
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && projected_ope_main()
