#!/usr/bin/env julia

# Low-N SO(5) DQCP diagnostics for the remaining OPE targets. This file
# deliberately does not update the shared registry. TTT is reported in both
# trace and isometric Clebsch conventions because the local Lambda=19 artifacts
# do not specify their invariant normalization. The S-probe diagonal ratios are
# explicitly current-orthogonalized diagnostics, not STT/SSS OPE coefficients:
# a nonzero lambda_SJJ contaminates this orthogonalization prescription.

include(joinpath(@__DIR__, "..", "dqcp_k_projection", "dqcp_projected_ope.jl"))
include(joinpath(@__DIR__, "so5_remaining_ope_cg.jl"))

using .SO5RemainingOPECG

function scaled_state(level, scale)
    abs(abs(scale) - 1) <= 1e-8 || error("State phase must have unit magnitude")
    return merge(level, (state=scale .* level.state,))
end

function require_nonzero(value, label; tolerance=1e-12)
    abs(value) > tolerance || error("$label vanished: $value")
    return value
end

function require_almost_real(value, label; tolerance=1e-8)
    abs(imag(value)) <= tolerance * max(abs(value), 1.0) || error(
        "$label has an unresolved imaginary part: $value",
    )
    return real(value)
end

function phase_bra_overlap_positive(level, operator, source; label="overlap")
    amplitude = require_nonzero(level.state' * operator * source.state, label)
    phase = amplitude / abs(amplitude)
    aligned = scaled_state(level, phase)
    check = aligned.state' * operator * source.state
    require_almost_real(check, "$label after bra-phase alignment") > 0 || error(
        "$label did not become positive after phase alignment",
    )
    return aligned, abs(amplitude)
end

function phase_ket_overlap_positive(level, bra, operator; label="overlap")
    amplitude = require_nonzero(bra.state' * operator * level.state, label)
    phase = conj(amplitude) / abs(amplitude)
    aligned = scaled_state(level, phase)
    check = bra.state' * operator * aligned.state
    require_almost_real(check, "$label after ket-phase alignment") > 0 || error(
        "$label did not become positive after phase alignment",
    )
    return aligned, abs(amplitude)
end

function sum_observables(coefficients, observables)
    length(coefficients) == length(observables) || error(
        "Coefficient and observable counts differ",
    )
    result = coefficients[1] * observables[1]
    for index in 2:length(observables)
        result = result + coefficients[index] * observables[index]
    end
    return StoreComps(result)
end

function full_singlet_observables(context, opt)
    spec = dqcp_model_spec(opt.nm, opt.u0, opt.v0)
    assert_dqcp_model(spec)
    FuzzifiED.ObsNormRadSq = spec.nm
    density = GetDensityObs(spec.nm, spec.nf)
    pairing = GetPairingObs(spec.nm, spec.nf, spec.omega; mom_incr=false)
    density_local = StoreComps(density' * density)
    pairing_local = StoreComps(pairing' * pairing)
    names = ["density_squared", "symplectic_pair_squared"]
    observables = Any[density_local, pairing_local]
    if opt.include_gradient
        phi_obs = GetDensityObs.(spec.nm, spec.nf, collect(SO5_GAMMAS))
        lap_phi = Laplacian.(phi_obs)
        gradient_local = StoreComps(reduce(+, [
            (phi_obs[index]' * lap_phi[index] + lap_phi[index]' * phi_obs[index]) / 2
            for index in eachindex(phi_obs)
        ]))
        push!(names, "so5_vector_gradient")
        push!(observables, gradient_local)
    end
    names == split(context.summary.generator_candidates, ';') || error(
        "Reconstructed singlet candidates do not match the generator fit",
    )
    raw_coefficients = [
        spec.u0 * context.summary.density_integral_scale,
        spec.v0 * context.summary.pair_integral_scale,
    ]
    opt.include_gradient && push!(raw_coefficients, 0.0)
    fitted_coefficients = parse.(Float64, split(context.summary.generator_coefficients, ';'))
    raw = sum_observables(raw_coefficients, observables)
    fitted = sum_observables(fitted_coefficients, observables)
    selected = context.use_fitted_generator ? fitted : raw
    return (
        names=names,
        candidates=observables,
        raw=raw,
        fitted=fitted,
        selected=selected,
        raw_coefficients=raw_coefficients,
        fitted_coefficients=fitted_coefficients,
    )
end

function vector_and_tensor_observables(nm)
    vector_density = [GetDensityObs(nm, NF_DQCP, matrix) for matrix in SO5_GAMMAS]
    gamma_plus = real.((SO5_GAMMAS[4] - im * SO5_GAMMAS[3]) / sqrt(2))
    density_plus = GetDensityObs(nm, NF_DQCP, gamma_plus)
    density_zero = vector_density[2]
    q23 = (density_zero' * vector_density[3] + vector_density[3]' * density_zero) / 2
    q24 = (density_zero' * vector_density[4] + vector_density[4]' * density_zero) / 2
    # sqrt(2) times the paper's independently-listed q11 polarization.  This
    # is the unit Cartesian F component and has the same vacuum overlap as G.
    tensor_f = StoreComps(q24 - im * q23)
    g_diagonal = (-1.0, 4.0, -1.0, -1.0, -1.0)
    tensor_g = sum_observables(
        collect(g_diagonal) ./ sqrt(20),
        Any[observable' * observable for observable in vector_density],
    )
    return (
        density_zero=density_zero,
        density_plus=density_plus,
        tensor_f=tensor_f,
        tensor_g=tensor_g,
    )
end

function aligned_primary_states(context, opt, microscopic)
    workspace = context.workspace
    sectors = workspace.sectors
    vacuum = materialize_projected_state(context.projections.singlet, 1)
    singlet = materialize_projected_state(context.projections.singlet, 2)
    phi = materialize_projected_state(context.projections.phi, 1)
    tensor = materialize_projected_state(context.projections.tensor, 1)
    tensor_zero = pick(
        context.levels.singlet_source, 0, 5; index=1, label="T zero-weight component",
    )

    phi00_basis = Basis(workspace.cfs00, [-1, 1, 1, -1, 1], workspace.qnf00)
    phi00_sector = (tag="q00_phi00_P-_W++-_Ry+", basis=phi00_basis)
    phi00_levels, _ = diagonalize_sector(
        phi00_sector, workspace.h_terms, workspace.l2_terms, workspace.c2_terms,
        opt.nstates; eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    phi00 = pick(phi00_levels, 0, 2; index=1, label="phi(0,0)")

    nzero_terms = SimplifyTerms(GetComponent(microscopic.density_zero, 0.0, 0.0))
    nplus_terms = SimplifyTerms(GetComponent(microscopic.density_plus, 0.0, 0.0))
    even_to_phi00 = Operator(sectors.singlet_source.basis, phi00_basis, nzero_terms; red_q=1)
    even_to_phi = Operator(
        sectors.singlet_source.basis, sectors.phi_source.basis, nplus_terms; red_q=1,
    )
    tensor_to_phi = Operator(
        sectors.tensor_source.basis, sectors.phi_source.basis, nzero_terms; red_q=1,
    )
    g_terms = SimplifyTerms(GetComponent(microscopic.tensor_g, 0.0, 0.0))
    g_singlet = Operator(sectors.singlet_source.basis, g_terms)
    f_terms = SimplifyTerms(GetComponent(microscopic.tensor_f, 0.0, 0.0))
    f_dagger_terms = SimplifyTerms(GetComponent(microscopic.tensor_f', 0.0, 0.0))
    f_forward = Operator(
        sectors.singlet_source.basis, sectors.tensor_source.basis, f_terms; red_q=0,
    )
    f_backward = Operator(
        sectors.tensor_source.basis, sectors.singlet_source.basis,
        f_dagger_terms; red_q=0,
    )

    phi00, density_normalization = phase_bra_overlap_positive(
        phi00, even_to_phi00, vacuum; label="<phi00|n2|vacuum>",
    )
    singlet, vvs_component = phase_ket_overlap_positive(
        singlet, phi00, even_to_phi00; label="<phi00|n2|S>",
    )
    phi, vector_overlap = phase_bra_overlap_positive(
        phi, even_to_phi, vacuum; label="<phi11|nplus|vacuum>",
    )
    tensor, vvt_component = phase_ket_overlap_positive(
        tensor, phi, tensor_to_phi; label="<phi11|n2|T11>",
    )
    tensor_f_overlap = tensor.state' * f_forward * vacuum.state
    tensor_f_overlap_back = vacuum.state' * f_backward * tensor.state
    tensor_f_conjugacy_error = abs(tensor_f_overlap - conj(tensor_f_overlap_back))
    tensor_f_conjugacy_error <= 1e-10 || error(
        "Tensor F forward/backward conjugacy failed: $tensor_f_conjugacy_error",
    )
    tensor_g_overlap_raw = require_nonzero(
        tensor_zero.state' * g_singlet * vacuum.state, "raw <T_G|Q_G|vacuum>",
    )
    overlap_norm_error = abs(abs(tensor_g_overlap_raw) - abs(tensor_f_overlap)) /
        max(abs(tensor_g_overlap_raw), abs(tensor_f_overlap), eps())
    overlap_norm_error <= 1e-10 || error(
        "Normalized tensor F/G vacuum overlaps disagree: $overlap_norm_error",
    )
    tensor_zero_phase = conj(tensor_f_overlap / tensor_g_overlap_raw)
    tensor_zero_phase /= abs(tensor_zero_phase)
    tensor_zero = scaled_state(tensor_zero, tensor_zero_phase)
    tensor_zero_overlap = tensor_zero.state' * g_singlet * vacuum.state
    tensor_phase_tie_error = abs(tensor_zero_overlap - tensor_f_overlap) /
        max(abs(tensor_zero_overlap), abs(tensor_f_overlap), eps())
    tensor_phase_tie_error <= 1e-10 || error(
        "T_G/T_F phase tie failed: $tensor_phase_tie_error",
    )
    f_vvs = vvs_component / density_normalization
    f_vvt = sqrt(2) * vvt_component / density_normalization
    return (
        vacuum=vacuum,
        singlet=singlet,
        phi=phi,
        phi00=phi00,
        tensor=tensor,
        tensor_zero=tensor_zero,
        tensor_zero_overlap=tensor_zero_overlap,
        tensor_f_overlap=tensor_f_overlap,
        tensor_f_conjugacy_error=tensor_f_conjugacy_error,
        tensor_overlap_norm_error=overlap_norm_error,
        tensor_phase_tie_error=tensor_phase_tie_error,
        density_normalization=density_normalization,
        vector_overlap=vector_overlap,
        f_vvs=f_vvs,
        f_vvt=f_vvt,
    )
end

function measure_singlet_terms(name, terms, context, states; allow_zero=false)
    sectors = context.workspace.sectors
    singlet_operator = Operator(sectors.singlet_source.basis, terms)
    tensor_operator = Operator(sectors.tensor_source.basis, terms)
    vacuum = states.vacuum.state
    singlet = states.singlet.state
    tensor = states.tensor.state
    overlap = singlet' * singlet_operator * vacuum
    overlap_back = vacuum' * singlet_operator * singlet
    overlap_real = require_almost_real(overlap, "$name <S|O_S|0>")
    vacuum_expectation = require_almost_real(
        vacuum' * singlet_operator * vacuum, "$name vacuum expectation",
    )
    s_expectation = require_almost_real(
        singlet' * singlet_operator * singlet, "$name S expectation",
    )
    t_expectation = require_almost_real(
        tensor' * tensor_operator * tensor, "$name T expectation",
    )
    if abs(overlap_real) <= 1e-12
        allow_zero || error("$name singlet overlap vanished: $overlap_real")
        return (
            name=name,
            overlap=overlap_real,
            overlap_back=require_almost_real(overlap_back, "$name backward singlet overlap"),
            vacuum_expectation=vacuum_expectation,
            s_expectation=s_expectation,
            t_expectation=t_expectation,
            s_diagonal_ratio=missing,
            t_diagonal_ratio=missing,
            s_diagonal_ratio_over_vvt=missing,
            t_diagonal_ratio_over_vvt=missing,
            hermiticity_error=abs(overlap - conj(overlap_back)),
            status="zero_vacuum_to_S_overlap_unusable",
        )
    end
    s_diagonal_ratio = (s_expectation - vacuum_expectation) / overlap_real
    t_diagonal_ratio = (t_expectation - vacuum_expectation) / overlap_real
    return (
        name=name,
        overlap=overlap_real,
        overlap_back=require_almost_real(overlap_back, "$name backward singlet overlap"),
        vacuum_expectation=vacuum_expectation,
        s_expectation=s_expectation,
        t_expectation=t_expectation,
        s_diagonal_ratio=s_diagonal_ratio,
        t_diagonal_ratio=t_diagonal_ratio,
        s_diagonal_ratio_over_vvt=s_diagonal_ratio / states.f_vvt,
        t_diagonal_ratio_over_vvt=t_diagonal_ratio / states.f_vvt,
        hermiticity_error=abs(overlap - conj(overlap_back)),
        status="finite_size_candidate",
    )
end

function current_orthogonalized_singlet_terms(name, observable, context, states)
    terms = SimplifyTerms(GetComponent(observable, 0.0, 0.0))
    sectors = context.workspace.sectors
    q_vacuum = Operator(sectors.singlet_source.basis, terms)
    q_current = Operator(sectors.tensor_target.basis, terms)
    h_vacuum = Operator(sectors.singlet_source.basis, context.workspace.h_terms)
    h_current = Operator(sectors.tensor_target.basis, context.workspace.h_terms)
    vacuum = states.vacuum.state
    current = context.anchors.current.state
    q0 = require_almost_real(vacuum' * q_vacuum * vacuum, "$name Q vacuum")
    qj = require_almost_real(current' * q_current * current, "$name Q current")
    e0 = require_almost_real(vacuum' * h_vacuum * vacuum, "$name H vacuum")
    ej = require_almost_real(current' * h_current * current, "$name H current")
    beta = (qj - q0) / require_nonzero(ej - e0, "$name current energy gap")
    orthogonalized = SimplifyTerms(terms - beta * context.workspace.h_terms)
    orthogonalized_vacuum = Operator(sectors.singlet_source.basis, orthogonalized)
    orthogonalized_current = Operator(sectors.tensor_target.basis, orthogonalized)
    residual = require_almost_real(
        current' * orthogonalized_current * current -
            vacuum' * orthogonalized_vacuum * vacuum,
        "$name current-orthogonality residual",
    )
    return (terms=orthogonalized, beta=beta, current_residual=residual)
end

function spread(values)
    finite = Float64[value for value in values if !ismissing(value) && isfinite(value)]
    isempty(finite) && return missing
    return maximum(finite) - minimum(finite)
end

function measure_tensor_candidate(microscopic, context, states)
    sectors = context.workspace.sectors
    g_terms = SimplifyTerms(GetComponent(microscopic.tensor_g, 0.0, 0.0))
    g_tensor = Operator(sectors.tensor_source.basis, g_terms)
    g_zero_sector = Operator(sectors.singlet_source.basis, g_terms)
    overlap = states.tensor_zero.state' * g_zero_sector * states.vacuum.state
    overlap_back = states.vacuum.state' * g_zero_sector * states.tensor_zero.state
    overlap_real = require_almost_real(overlap, "<T_G|Q_G|0>")
    require_nonzero(overlap_real, "zero-weight tensor overlap")
    component_weight = require_almost_real(
        states.tensor.state' * g_tensor * states.tensor.state,
        "<T_F|Q_G|T_F>",
    )
    component_zero = require_almost_real(
        states.tensor_zero.state' * g_zero_sector * states.tensor_zero.state,
        "<T_G|Q_G|T_G>",
    )
    vacuum_component = require_almost_real(
        states.vacuum.state' * g_zero_sector * states.vacuum.state,
        "<0|Q_G|0>",
    )
    trace_cg_weight = real(paper_ttt_trace_component())
    trace_cg_zero = 3 / sqrt(20)
    iso_scale = ttt_isometric_scale(5)
    lambda_trace_weight = component_weight / (overlap_real * trace_cg_weight)
    lambda_trace_zero = component_zero / (overlap_real * trace_cg_zero)
    lambda_isometric_weight = lambda_trace_weight / iso_scale
    lambda_isometric_zero = lambda_trace_zero / iso_scale
    component_ratio = component_zero / component_weight
    return (
        overlap=overlap_real,
        overlap_back=require_almost_real(overlap_back, "backward tensor overlap"),
        component_weight=component_weight,
        component_zero=component_zero,
        component_ratio=component_ratio,
        vacuum_component=vacuum_component,
        trace_cg_weight=trace_cg_weight,
        trace_cg_zero=trace_cg_zero,
        isometric_scale=iso_scale,
        lambda_trace_weight=lambda_trace_weight,
        lambda_trace_zero=lambda_trace_zero,
        lambda_isometric_weight=lambda_isometric_weight,
        lambda_isometric_zero=lambda_isometric_zero,
        trace_weight_over_vvt=lambda_trace_weight / states.f_vvt,
        trace_zero_over_vvt=lambda_trace_zero / states.f_vvt,
        isometric_weight_over_vvt=lambda_isometric_weight / states.f_vvt,
        isometric_zero_over_vvt=lambda_isometric_zero / states.f_vvt,
        hermiticity_error=abs(overlap - conj(overlap_back)),
        wigner_eckart_relative_error=abs(lambda_trace_zero - lambda_trace_weight) /
            max(abs(lambda_trace_zero), abs(lambda_trace_weight), eps()),
    )
end

function remaining_ope_row(opt)
    context = run(opt; return_context=true)
    all(projection.accepted for projection in values(context.projections)) || error(
        "A K-projected primary channel failed its acceptance gate",
    )
    microscopic = vector_and_tensor_observables(opt.nm)
    states = aligned_primary_states(context, opt, microscopic)
    singlet_observables = full_singlet_observables(context, opt)
    density_orthogonalized = current_orthogonalized_singlet_terms(
        "density_squared", singlet_observables.candidates[1], context, states,
    )
    pairing_orthogonalized = current_orthogonalized_singlet_terms(
        "symplectic_pair_squared", singlet_observables.candidates[2], context, states,
    )
    fitted_orthogonalized = current_orthogonalized_singlet_terms(
        "fitted_dqcp_generator", singlet_observables.fitted, context, states,
    )
    density_squared = measure_singlet_terms(
        "density_squared_current_orthogonalized",
        density_orthogonalized.terms, context, states,
    )
    pairing_squared = measure_singlet_terms(
        "symplectic_pair_squared_current_orthogonalized",
        pairing_orthogonalized.terms, context, states,
    )
    fitted = measure_singlet_terms(
        "fitted_dqcp_generator_current_orthogonalized",
        fitted_orthogonalized.terms, context, states,
    )
    raw_terms = SimplifyTerms(GetComponent(singlet_observables.raw, 0.0, 0.0))
    raw = measure_singlet_terms(
        "raw_energy_density", raw_terms, context, states; allow_zero=true,
    )
    selected = density_squared
    tensor = measure_tensor_candidate(microscopic, context, states)
    max_hermiticity_error = maximum((
        raw.hermiticity_error, fitted.hermiticity_error,
        tensor.hermiticity_error,
    ))
    max_hermiticity_error <= 1e-8 || error(
        "Remaining-OPE Hermiticity gate failed: $max_hermiticity_error",
    )
    tensor.wigner_eckart_relative_error <= 1e-8 || error(
        "TTT zero/weight component gate failed: $(tensor.wigner_eckart_relative_error)",
    )
    abs(tensor.vacuum_component) <= 1e-8 * max(abs(tensor.component_zero), 1.0) || error(
        "SO(5)-traceless tensor has nonzero vacuum expectation: $(tensor.vacuum_component)",
    )
    max_current_orthogonality_residual = maximum(abs.((
        density_orthogonalized.current_residual,
        pairing_orthogonalized.current_residual,
        fitted_orthogonalized.current_residual,
    )))
    max_current_orthogonality_residual <= 1e-8 || error(
        "Current-orthogonality gate failed: $max_current_orthogonality_residual",
    )
    current_orthogonalized_probe_spread_s = spread((
        density_squared.s_diagonal_ratio,
        pairing_squared.s_diagonal_ratio,
        fitted.s_diagonal_ratio,
    ))
    current_orthogonalized_probe_spread_t = spread((
        density_squared.t_diagonal_ratio,
        pairing_squared.t_diagonal_ratio,
        fitted.t_diagonal_ratio,
    ))
    maximum((
        current_orthogonalized_probe_spread_s,
        current_orthogonalized_probe_spread_t,
    )) <= 1e-8 || error(
        "Current-orthogonalized singlet probes disagree: " *
        "S=$current_orthogonalized_probe_spread_s, " *
        "T=$current_orthogonalized_probe_spread_t",
    )
    return (
        model_id=MODEL_ID,
        nm=opt.nm,
        u0=opt.u0,
        v0=opt.v0,
        delta_s=context.summary.delta_s,
        delta_t=context.summary.delta_t,
        f_vvs=states.f_vvs,
        f_vvt=states.f_vvt,
        raw_energy_density_status=raw.status,
        raw_energy_density_overlap=raw.overlap,
        s_diagonal_ratio_density_squared=density_squared.s_diagonal_ratio,
        t_diagonal_ratio_density_squared=density_squared.t_diagonal_ratio,
        s_diagonal_ratio_over_vvt_density_squared=density_squared.s_diagonal_ratio_over_vvt,
        t_diagonal_ratio_over_vvt_density_squared=density_squared.t_diagonal_ratio_over_vvt,
        s_diagonal_ratio_pairing_squared=pairing_squared.s_diagonal_ratio,
        t_diagonal_ratio_pairing_squared=pairing_squared.t_diagonal_ratio,
        s_diagonal_ratio_over_vvt_pairing_squared=pairing_squared.s_diagonal_ratio_over_vvt,
        t_diagonal_ratio_over_vvt_pairing_squared=pairing_squared.t_diagonal_ratio_over_vvt,
        s_diagonal_ratio_fitted=fitted.s_diagonal_ratio,
        t_diagonal_ratio_fitted=fitted.t_diagonal_ratio,
        s_diagonal_ratio_over_vvt_fitted=fitted.s_diagonal_ratio_over_vvt,
        t_diagonal_ratio_over_vvt_fitted=fitted.t_diagonal_ratio_over_vvt,
        density_current_orthogonalization_beta=density_orthogonalized.beta,
        pairing_current_orthogonalization_beta=pairing_orthogonalized.beta,
        fitted_current_orthogonalization_beta=fitted_orthogonalized.beta,
        max_current_orthogonality_residual=max_current_orthogonality_residual,
        selected_current_orthogonalized_probe=selected.name,
        s_diagonal_ratio_selected=selected.s_diagonal_ratio,
        t_diagonal_ratio_selected=selected.t_diagonal_ratio,
        s_diagonal_ratio_over_vvt_selected=selected.s_diagonal_ratio_over_vvt,
        t_diagonal_ratio_over_vvt_selected=selected.t_diagonal_ratio_over_vvt,
        current_orthogonalized_probe_spread_s=current_orthogonalized_probe_spread_s,
        current_orthogonalized_probe_spread_t=current_orthogonalized_probe_spread_t,
        lambda_ttt_trace_weight=tensor.lambda_trace_weight,
        lambda_ttt_trace_zero=tensor.lambda_trace_zero,
        lambda_ttt_isometric_weight=tensor.lambda_isometric_weight,
        lambda_ttt_isometric_zero=tensor.lambda_isometric_zero,
        ttt_trace_weight_over_vvt=tensor.trace_weight_over_vvt,
        ttt_trace_zero_over_vvt=tensor.trace_zero_over_vvt,
        ttt_isometric_weight_over_vvt=tensor.isometric_weight_over_vvt,
        ttt_isometric_zero_over_vvt=tensor.isometric_zero_over_vvt,
        ttt_component_zero_over_weight=tensor.component_ratio,
        ttt_wigner_eckart_relative_error=tensor.wigner_eckart_relative_error,
        vvt_component_cg=real(paper_vvt_component()),
        ttt_trace_weight_component_cg=tensor.trace_cg_weight,
        ttt_trace_zero_component_cg=tensor.trace_cg_zero,
        ttt_isometric_scale=tensor.isometric_scale,
        singlet_overlap_selected=selected.overlap,
        tensor_overlap=tensor.overlap,
        tensor_f_overlap=states.tensor_f_overlap,
        tensor_f_conjugacy_error=states.tensor_f_conjugacy_error,
        tensor_overlap_norm_error=states.tensor_overlap_norm_error,
        tensor_phase_tie_error=states.tensor_phase_tie_error,
        tensor_zero_weight_vacuum=tensor.vacuum_component,
        max_hermiticity_error=max_hermiticity_error,
        generator_fit_condition=context.summary.generator_fit_condition,
        generator_fit_accepted=context.summary.generator_fit_accepted,
        k2_singlet_accepted=context.summary.k2_singlet_accepted,
        k2_tensor_accepted=context.summary.k2_tensor_accepted,
        primary_projection="dqcp_K2_projected",
        normalization="unit_states;paper_VVT;TTT_trace_and_isometric_both_reported;S_probe_current_orthogonalized_not_primary",
        status="TTT_finite_size_provisional_bootstrap_CG_unverified;STT_SSS_not_determined",
    )
end

function remaining_ope_main(args=ARGS)
    opt = parse_cli(args)
    row = remaining_ope_row(opt)
    mkpath(opt.outdir)
    output = joinpath(opt.outdir, "remaining_ope.csv")
    write_rows(output, [row])
    @printf(
        "N=%d diagnostic S/VVT=%.8f diagnostic T/VVT=%.8f ttt/vvt(trace)=%.8f ttt/vvt(iso)=%.8f\n",
        opt.nm, row.s_diagonal_ratio_over_vvt_selected,
        row.t_diagonal_ratio_over_vvt_selected,
        row.ttt_trace_zero_over_vvt, row.ttt_isometric_zero_over_vvt,
    )
    println("wrote $output")
    return row
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && remaining_ope_main()
