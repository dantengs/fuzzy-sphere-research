#!/usr/bin/env julia

module DirectExternalOPEN6N9

using Dates
using LinearAlgebra
using Printf
using Random
using SHA
import Base: run

export CandidateResponse, IsolationResult, isolate_primary_singlet,
       k2_we_weight, h_diagonalize_accepted_subspace, ttt_conventions,
       operator_bundle, candidate_isolation, measure_channels,
       run_direct, self_test, main

const PROTOCOL_ID = "dqcp-vst-blind-comparison/v1"
const MODEL_ID_DIRECT = "so5_dqcp_sp4_half_filled"
const THRESHOLDS = (0.20, 0.25, 0.30)
const COMMON_PHASE_TOL = 1e-8
const PROJECTION_TOL = 1e-10
const BREAKPOINT_MARGIN_MIN = 0.05
const NESTED_PROJECTOR_WEIGHT_TOL = 1e-12
const RAW_SYMMETRY_RESIDUAL_TOL = 5e-7
const PROJECT_ROOT = normpath(get(
    ENV, "DQCP_PROJECT_ROOT", joinpath(@__DIR__, "..", "..", ".."),
))
const DQCP_SOURCE_ROOT = if isfile(joinpath(PROJECT_ROOT, "Project.toml")) &&
        isdir(joinpath(PROJECT_ROOT, "dqcp_k_projection"))
    PROJECT_ROOT
else
    joinpath(PROJECT_ROOT, "dqcp_reproduction")
end
const LEGACY_SOURCE = normpath(joinpath(
    DQCP_SOURCE_ROOT, "dqcp_analysis", "so5_dqcp_remaining_ope.jl",
))
const PROJECT_TOML = joinpath(DQCP_SOURCE_ROOT, "Project.toml")
const MANIFEST_TOML = joinpath(DQCP_SOURCE_ROOT, "Manifest.toml")
const PROJECTED_OPE_SOURCE = joinpath(
    DQCP_SOURCE_ROOT, "dqcp_k_projection", "dqcp_projected_ope.jl",
)
const K_PROJECTION_SOURCE = joinpath(
    DQCP_SOURCE_ROOT, "dqcp_k_projection", "dqcp_k_projection.jl",
)
const CG_SOURCE = joinpath(DQCP_SOURCE_ROOT, "dqcp_analysis", "so5_remaining_ope_cg.jl")
const BACKEND_LOADED = Ref(false)

struct DirectBlocker <: Exception
    code::String
    detail::String
end
Base.showerror(io::IO, blocker::DirectBlocker) =
    print(io, blocker.code, ": ", blocker.detail)

const SOURCE_ONLY_MODE = lowercase(get(
    ENV, "DIRECT_EXTERNAL_OPE_SOURCE_ONLY", "false",
)) in ("true", "1", "yes") || any(
    arg -> arg in ("--self-test=true", "--self-test=1", "--self-test=yes"), ARGS,
)

# Include before the numerical methods below are compiled.  Including the
# legacy source from inside `main` creates Julia world-age failures because
# `parse_cli`, `run`, `Operator`, and the F/G constructors are then newer than
# the already-compiled caller.
if !SOURCE_ONLY_MODE
    isfile(LEGACY_SOURCE) || error("LEGACY_SOURCE_MISSING: $LEGACY_SOURCE")
    isfile(PROJECT_TOML) || error("PROJECT_TOML_MISSING: $PROJECT_TOML")
    isfile(MANIFEST_TOML) || error("MANIFEST_TOML_MISSING: $MANIFEST_TOML")
    include(LEGACY_SOURCE)
    BACKEND_LOADED[] = true
end

struct CandidateResponse
    names::Vector{String}
    stress::Vector{ComplexF64}
    singlet::Vector{ComplexF64}
    action_norms::Vector{Float64}
    hamiltonian_stress::ComplexF64
end

struct IsolationResult
    beta::Vector{Float64}
    condition::Float64
    stress_residual::Float64
    singlet_residual::Float64
    rescaling_replay_error::Float64
    stress_phase::ComplexF64
    stress_imaginary_fraction::Float64
    singlet_imaginary_fraction::Float64
end

function load_backend!()
    BACKEND_LOADED[] && return
    throw(DirectBlocker(
        "SOURCE_ONLY_PROCESS",
        "restart without --self-test and without DIRECT_EXTERNAL_OPE_SOURCE_ONLY",
    ))
end

function phase_aligned_real(values::AbstractVector{<:Complex}, label::AbstractString)
    pivot = findfirst(value -> abs(value) > 1e-14, values)
    pivot === nothing && throw(DirectBlocker("ZERO_RESPONSE", String(label)))
    phase = conj(values[pivot]) / abs(values[pivot])
    aligned = phase .* values
    leakage = norm(imag.(aligned)) / max(norm(aligned), eps(Float64))
    leakage <= COMMON_PHASE_TOL || throw(DirectBlocker(
        "COMMON_PHASE_FAILURE", "$label imaginary_fraction=$leakage",
    ))
    return real.(aligned), phase, leakage
end

"""Locked two-candidate stress-null isolation, including a rescaling replay."""
function isolate_primary_singlet(response::CandidateResponse; condition_max=1e5)
    length(response.names) == 2 || throw(DirectBlocker(
        "CANDIDATE_BASIS_MISMATCH", "expected density_squared,pairing_squared",
    ))
    response.names == ["density_squared", "symplectic_pair_squared"] ||
        throw(DirectBlocker("CANDIDATE_ORDER_MISMATCH", join(response.names, ';')))
    all(>(0.0), response.action_norms) || throw(DirectBlocker(
        "ZERO_CANDIDATE_ACTION", repr(response.action_norms),
    ))
    abs(response.hamiltonian_stress) > COMMON_PHASE_TOL || throw(DirectBlocker(
        "H_STRESS_RESPONSE_VANISHED", repr(response.hamiltonian_stress),
    ))
    stress, stress_phase, stress_imag = phase_aligned_real(response.stress, "stress")
    # S has already been fixed by the canonical positive VVS response.  A
    # second independent S phase rotation here would silently change the sign
    # convention.  The microscopic operator coefficients, not the S state,
    # must enforce <S|O_S|0>=+1.
    singlet_imag = norm(imag.(response.singlet)) /
        max(norm(response.singlet), eps(Float64))
    singlet_imag <= COMMON_PHASE_TOL || throw(DirectBlocker(
        "CANONICAL_S_RESPONSE_COMPLEX",
        "imaginary_fraction=$singlet_imag after VVS phase fixing",
    ))
    singlet = real.(response.singlet)
    R = [stress[1] stress[2]; singlet[1] singlet[2]]
    scaled = R * Diagonal(1 ./ response.action_norms)
    row_norms = [norm(scaled[row, :]) for row in axes(scaled, 1)]
    all(>(0.0), row_norms) || throw(DirectBlocker(
        "ZERO_RESPONSE_ROW", repr(row_norms),
    ))
    condition = cond(Diagonal(1 ./ row_norms) * scaled)
    condition <= condition_max || throw(DirectBlocker(
        "ISOLATION_ILL_CONDITIONED", "normalized_condition=$condition limit=$condition_max",
    ))
    beta = R \ [0.0, 1.0]
    stress_residual = abs(dot(stress, beta)) /
        max(norm(stress) * norm(beta), eps(Float64))
    singlet_residual = abs(dot(singlet, beta) - 1.0)
    stress_residual <= COMMON_PHASE_TOL || throw(DirectBlocker(
        "STRESS_NULL_FAILURE", "relative_residual=$stress_residual",
    ))
    singlet_residual <= COMMON_PHASE_TOL || throw(DirectBlocker(
        "S_NORMALIZATION_FAILURE", "residual=$singlet_residual",
    ))

    # If B'_a=r_a B_a, beta'_a=beta_a/r_a.  This replay catches the common
    # but scientifically material mistake of conditioning the unscaled R.
    replay_scale = [2.0, -3.0]
    R_replay = R * Diagonal(replay_scale)
    beta_replay = R_replay \ [0.0, 1.0]
    replay_error = norm(replay_scale .* beta_replay - beta) /
        max(norm(beta), eps(Float64))
    replay_error <= COMMON_PHASE_TOL || throw(DirectBlocker(
        "CANDIDATE_RESCALING_FAILURE", "relative_error=$replay_error",
    ))
    return IsolationResult(
        beta, condition, stress_residual, singlet_residual, replay_error,
        stress_phase, stress_imag, singlet_imag,
    )
end

k2_we_weight(ell::Int, target_ell::Int) = if target_ell == ell + 1
    (2ell + 3) / (ell + 1)
elseif ell > 0 && target_ell == ell - 1
    (2ell - 1) / ell
else
    throw(ArgumentError("K only joins ell to ell+/-1"))
end

function fixed_phase(values::AbstractVector{<:Complex})
    pivot = argmax(abs.(values))
    abs(values[pivot]) > 1e-14 || throw(DirectBlocker(
        "ZERO_PROJECTED_COEFFICIENT", "all coefficients vanished",
    ))
    phase = conj(values[pivot]) / abs(values[pivot])
    phased = phase .* values
    return phased, norm(imag.(phased)) / max(norm(phased), eps(Float64))
end

"""Return accepted-subspace coefficients ordered only by projected H."""
function h_diagonalize_accepted_subspace(q::AbstractMatrix, energies::AbstractVector)
    size(q, 1) == length(energies) || throw(DimensionMismatch(
        "accepted K2 basis and source-energy count differ",
    ))
    hdiag = Diagonal(Float64.(energies))
    decomposition = eigen(Hermitian(q' * hdiag * q))
    order = sortperm(real.(decomposition.values))
    return q * decomposition.vectors[:, order], real.(decomposition.values[order])
end

level_matches(row, ell::Int, c2::Real) =
    row.ell == ell && abs(real(row.c2) - c2) < 8e-4

function _k2_projection(terms, source_sector, target_sector, source_levels,
        target_levels, ell::Int, c2::Real; threshold=0.25,
        expected_count::Int, channel::String)
    isempty(target_levels) && throw(DirectBlocker("EMPTY_TARGET", channel))
    target_ceiling = maximum(row.energy for row in target_levels)
    sources_all = sort(filter(row -> level_matches(row, ell, c2), source_levels);
        by=row -> (row.energy, row.index))
    sources = filter(row -> row.energy < target_ceiling - 1e-8, sources_all)
    targets = sort(filter(row ->
        abs(real(row.c2) - c2) < 8e-4 && abs(row.ell - ell) == 1,
        target_levels); by=row -> (row.energy, row.index))
    isempty(sources) && throw(DirectBlocker("NO_SOURCE_STATES", channel))
    isempty(targets) && throw(DirectBlocker("NO_K_TARGET_STATES", channel))
    operator = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    lambda = zeros(ComplexF64, length(targets), length(sources))
    for i in eachindex(targets), j in eachindex(sources)
        if targets[i].energy < sources[j].energy - 1e-10
            lambda[i, j] = sqrt(k2_we_weight(ell, targets[i].ell)) *
                (targets[i].state' * operator * sources[j].state)
        end
    end
    raw_k2 = lambda' * lambda
    hermiticity_error = norm(raw_k2 - raw_k2') / max(norm(raw_k2), eps(Float64))
    hermiticity_error <= 1e-10 || throw(DirectBlocker(
        "RAW_K2_NONHERMITIAN", "$channel relative_error=$hermiticity_error",
    ))
    decomposition = eigen(Hermitian((raw_k2 + raw_k2') / 2))
    order = sortperm(real.(decomposition.values))
    values = real.(decomposition.values[order])
    eigenvectors = decomposition.vectors[:, order]
    minimum(values) >= -1e-10 || throw(DirectBlocker(
        "NEGATIVE_K2", "$channel minimum=$(minimum(values))",
    ))
    counts = [count(value -> value <= point + 1e-12, values) for point in THRESHOLDS]
    threshold_count = count(value -> value <= threshold + 1e-12, values)
    threshold_count > 0 || throw(DirectBlocker(
        "NO_ACCEPTED_K2_MODE", "$channel threshold=$threshold",
    ))
    q = eigenvectors[:, 1:threshold_count]
    hdiag = Diagonal([row.energy for row in sources])
    coefficients, projected_energies = h_diagonalize_accepted_subspace(
        q, [row.energy for row in sources],
    )
    projected = NamedTuple[]
    for mode in axes(coefficients, 2)
        coeff = coefficients[:, mode]
        coeff_norm_error = abs(real(dot(coeff, coeff)) - 1)
        k2_expect = real(dot(coeff, raw_k2 * coeff))
        k2_residual = norm(raw_k2 * coeff - k2_expect * coeff) /
            max(norm(raw_k2 * coeff), abs(k2_expect), 1.0)
        energy = projected_energies[mode]
        energy2 = real(dot(coeff, hdiag * hdiag * coeff))
        coeff_fixed, phase_imag = fixed_phase(coeff)
        weights = sort(abs2.(coeff); rev=true)
        push!(projected, (
            index=mode,
            energy=energy,
            energy_variance=max(energy2 - energy^2, 0.0),
            k2=k2_expect,
            coefficients=coeff_fixed,
            norm_error=coeff_norm_error,
            phase_imaginary_fraction=phase_imag,
            k2_subspace_residual=k2_residual,
            dominant_raw_index=sources[argmax(abs2.(coeff))].index,
            top_weight=weights[1],
            runner_up_weight=length(weights) > 1 ? weights[2] : 0.0,
        ))
    end
    closure_margin = target_ceiling - maximum(row.energy for row in sources)
    max_source_l2_residual = maximum(row.l2_residual for row in sources)
    max_source_c2_residual = maximum(row.c2_residual for row in sources)
    nearest_breakpoint_margin = minimum(abs.(values .- threshold))
    projector = q * q'
    return (
        channel=channel, ell=ell, c2=Float64(c2), values=values,
        projected=projected, source_levels=sources, target_levels=targets,
        projector=projector, counts=counts, threshold_count=threshold_count,
        expected_count=expected_count,
        raw_hermiticity_error=hermiticity_error,
        max_source_l2_residual=max_source_l2_residual,
        max_source_c2_residual=max_source_c2_residual,
        closure_margin=closure_margin,
        closure_missing_source_count=length(sources_all) - length(sources),
        nearest_breakpoint_margin=nearest_breakpoint_margin,
        threshold_counts_match=length(unique(counts)) == 1,
        expected_count_match=threshold_count >= expected_count,
        target_ceiling=target_ceiling,
    )
end

function qualify_projection(terms, source_sector, target_sector, source_levels,
        target_levels, nested_target_count::Int, ell::Int, c2::Real;
        expected_count::Int, ordinal::Int, channel::String)
    full = _k2_projection(
        terms, source_sector, target_sector, source_levels, target_levels, ell, c2;
        expected_count=expected_count, channel=channel,
    )
    nested_count = min(nested_target_count, length(target_levels))
    nested_count < length(target_levels) || throw(DirectBlocker(
        "NESTED_CUTOFF_NOT_DISTINCT", "$channel nested=$nested_count full=$(length(target_levels))",
    ))
    nested = _k2_projection(
        terms, source_sector, target_sector, source_levels,
        target_levels[1:nested_count], ell, c2;
        expected_count=expected_count, channel=channel * "_nested",
    )
    nested_missing = length(full.source_levels) - length(nested.source_levels)
    projector_weight_difference = Inf
    projector_frobenius_difference = Inf
    if nested_missing == 0 && length(full.source_levels) == length(nested.source_levels)
        projector_weight_difference = maximum(abs.(
            real.(diag(full.projector)) .- real.(diag(nested.projector)),
        ))
        projector_frobenius_difference = norm(full.projector - nested.projector)
    end
    ordinal <= length(full.projected) || throw(DirectBlocker(
        "FIXED_ORDINAL_UNAVAILABLE",
        "$channel ordinal=$ordinal accepted=$(length(full.projected))",
    ))
    mode = full.projected[ordinal]
    raw_states = full.source_levels
    state = zeros(ComplexF64, length(raw_states[1].state))
    for (coefficient, raw) in zip(mode.coefficients, raw_states)
        state .+= coefficient .* raw.state
    end
    state_norm_error = abs(real(dot(state, state)) - 1)
    raw_energy_order = [row.index for row in raw_states]
    gates = (
        threshold_counts_match=full.threshold_counts_match,
        expected_count_match=full.expected_count_match,
        breakpoint=full.nearest_breakpoint_margin >= BREAKPOINT_MARGIN_MIN,
        closure=full.closure_margin > 0 && full.closure_missing_source_count == 0,
        nested=nested_missing == 0 &&
            projector_weight_difference <= NESTED_PROJECTOR_WEIGHT_TOL,
        norm=max(mode.norm_error, state_norm_error) <= PROJECTION_TOL,
        phase=mode.phase_imaginary_fraction <= PROJECTION_TOL,
        k2_residual=mode.k2_subspace_residual <= PROJECTION_TOL,
        raw_symmetry=max(full.max_source_l2_residual,
            full.max_source_c2_residual) <= RAW_SYMMETRY_RESIDUAL_TOL,
        fingerprint=mode.top_weight >= 0.8 && mode.runner_up_weight <= 0.2,
    )
    accepted = all(values(gates))
    leg = merge(mode, (
        id=channel,
        state=state,
        raw_state_indices=raw_energy_order,
        state_norm_error=state_norm_error,
        nested_missing_source_count=nested_missing,
        nested_projector_weight_difference=projector_weight_difference,
        nested_projector_frobenius_difference=projector_frobenius_difference,
        accepted=accepted,
        gates=gates,
    ))
    return full, nested, leg
end

function phase_bra_positive(level, operator, ket; label)
    amplitude = level.state' * operator * ket.state
    abs(amplitude) > 1e-14 || throw(DirectBlocker("ZERO_CANONICAL_OVERLAP", label))
    phase = amplitude / abs(amplitude)
    aligned = merge(level, (state=phase .* level.state,))
    check = aligned.state' * operator * ket.state
    abs(imag(check)) <= COMMON_PHASE_TOL * max(abs(check), 1.0) ||
        throw(DirectBlocker("CANONICAL_PHASE_FAILURE", label))
    real(check) > 0 || throw(DirectBlocker("CANONICAL_SIGN_FAILURE", label))
    return aligned, real(check)
end

function phase_ket_positive(level, bra, operator; label)
    amplitude = bra.state' * operator * level.state
    abs(amplitude) > 1e-14 || throw(DirectBlocker("ZERO_CANONICAL_OVERLAP", label))
    phase = conj(amplitude) / abs(amplitude)
    aligned = merge(level, (state=phase .* level.state,))
    return aligned, real(bra.state' * operator * aligned.state)
end

function real_checked(value, label; tolerance=COMMON_PHASE_TOL)
    abs(imag(value)) <= tolerance * max(abs(value), 1.0) || throw(DirectBlocker(
        "UNRESOLVED_COMPLEX_PHASE", "$label value=$value",
    ))
    return real(value)
end

function ttt_conventions(amplitude::Complex, zt::Real, trace_component::Real)
    abs(zt) > 1e-14 || throw(DirectBlocker("ZERO_T_NORMALIZER", repr(zt)))
    abs(trace_component) > 1e-14 || throw(DirectBlocker("ZERO_TTT_CG", repr(trace_component)))
    trace = real_checked(amplitude / (zt * trace_component), "TTT")
    return (
        trace=trace,
        isometric=sqrt(27 / 20) * trace,
        trace_squared=trace^2,
        isometric_squared=(27 / 20) * trace^2,
        trace_to_isometric_cg_scale=sqrt(20 / 27),
    )
end

function csv_escape(value)
    text = value === missing ? "" : string(value)
    if occursin(',', text) || occursin('"', text) || occursin('\n', text)
        return "\"" * replace(text, "\"" => "\"\"") * "\""
    end
    return text
end

function csv_body(rows)
    isempty(rows) && return ""
    columns = propertynames(first(rows))
    io = IOBuffer()
    println(io, join(string.(columns), ','))
    for row in rows
        propertynames(row) == columns || error("heterogeneous CSV rows")
        println(io, join((csv_escape(getproperty(row, column)) for column in columns), ','))
    end
    return String(take!(io))
end

function sha256_file(path)
    open(path, "r") do stream
        return bytes2hex(sha256(stream))
    end
end

function write_text_create_only(path, body)
    ispath(path) && error("create-only file exists: $path")
    # The staging directory is unique and private to this process.  Julia 1.10
    # does not expose C's `x` mode, so the explicit existence check plus `w`
    # is the create-only primitive inside that already-created directory.
    open(path, "w") do io
        write(io, body)
    end
end

function publish_create_only(outdir, staging, files; status)
    ispath(outdir) && error("create-only output exists: $outdir")
    for (name, body) in files
        occursin("..", name) && error("path traversal: $name")
        destination = joinpath(staging, name)
        mkpath(dirname(destination))
        write_text_create_only(destination, body)
    end
    write_text_create_only(joinpath(staging, status), "$status\n")
    receipt_names = String[]
    for (root, _, names) in walkdir(staging), name in names
        name == "SHA256SUMS" && continue
        relative = replace(relpath(joinpath(root, name), staging), '\\' => '/')
        push!(receipt_names, relative)
    end
    sort!(receipt_names)
    receipt = join(("$name,$(sha256_file(joinpath(staging, split(name, '/')...)))"
        for name in receipt_names), '\n') * "\n"
    write_text_create_only(joinpath(staging, "SHA256SUMS"), receipt)
    mv(staging, outdir)
    return outdir
end

function parse_direct_args(args)
    direct = Dict(
        "nested-target-states" => "24",
        "pilot" => "false",
        "self-test" => "false",
    )
    base = String[]
    for arg in args
        pair = startswith(arg, "--") ? split(arg[3:end], '='; limit=2) : String[]
        if length(pair) == 2 && haskey(direct, pair[1])
            direct[pair[1]] = pair[2]
        else
            push!(base, arg)
        end
    end
    parse_boolean(raw) = lowercase(raw) in ("true", "1", "yes") ? true :
        lowercase(raw) in ("false", "0", "no") ? false : error("invalid boolean: $raw")
    return (
        base_args=base,
        nested_target_states=parse(Int, direct["nested-target-states"]),
        pilot=parse_boolean(direct["pilot"]),
        self_test=parse_boolean(direct["self-test"]),
    )
end

function projection_row(nm, full, leg)
    return (
        protocol_id=PROTOCOL_ID, model_id=MODEL_ID_DIRECT, N=nm,
        leg=leg.id, SO5_c2=full.c2, spin=full.ell,
        fixed_ordinal=leg.index,
        selection_identity="accepted_KK_subspace_H_diagonalized_fixed_ordinal",
        raw_state_indices=join(leg.raw_state_indices, ';'),
        k2=leg.k2, energy=leg.energy, energy_variance=leg.energy_variance,
        threshold_count_0p20=full.counts[1],
        threshold_count_0p25=full.counts[2],
        threshold_count_0p30=full.counts[3],
        expected_count=full.expected_count,
        threshold_counts_match=full.threshold_counts_match,
        expected_count_match=full.expected_count_match,
        nearest_breakpoint_margin=full.nearest_breakpoint_margin,
        raw_k2_relative_hermiticity_error=full.raw_hermiticity_error,
        max_source_l2_residual=full.max_source_l2_residual,
        max_source_c2_residual=full.max_source_c2_residual,
        raw_symmetry_residual_limit=RAW_SYMMETRY_RESIDUAL_TOL,
        closure_margin=full.closure_margin,
        closure_missing_source_count=full.closure_missing_source_count,
        nested_missing_source_count=leg.nested_missing_source_count,
        nested_projector_weight_difference=leg.nested_projector_weight_difference,
        nested_projector_frobenius_difference=leg.nested_projector_frobenius_difference,
        projection_norm_error=max(leg.norm_error, leg.state_norm_error),
        projection_phase_imaginary_fraction=leg.phase_imaginary_fraction,
        projection_k2_subspace_residual=leg.k2_subspace_residual,
        top_normalized_weight=leg.top_weight,
        runner_up_weight=leg.runner_up_weight,
        accepted=leg.accepted,
    )
end

function build_phi00_workspace(context, opt)
    workspace = context.workspace
    source_basis = Basis(workspace.cfs00, [-1, 1, 1, -1, 1], workspace.qnf00)
    target_basis = Basis(workspace.cfs00, [-1, 1, 1, -1, -1], workspace.qnf00)
    source_sector = (tag="q00_phi00_P-_W++-_Ry+", basis=source_basis)
    target_sector = (tag="q00_phi00_P-_W++-_Ry-", basis=target_basis)
    source_levels, source_diagnostics = diagonalize_sector(
        source_sector, workspace.h_terms, workspace.l2_terms, workspace.c2_terms,
        opt.nstates; eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    target_levels, target_diagnostics = diagonalize_sector(
        target_sector, workspace.h_terms, workspace.l2_terms, workspace.c2_terms,
        opt.target_nstates; eig_tol=opt.eig_tol, ncv=opt.ncv, num_th=opt.num_th,
    )
    return (
        source=source_sector, target=target_sector,
        source_levels=source_levels, target_levels=target_levels,
        diagnostics=(source_diagnostics, target_diagnostics),
    )
end

function build_and_align_states(context, opt, nested_target_states)
    sectors = context.workspace.sectors
    levels = context.levels
    phi00 = build_phi00_workspace(context, opt)
    specifications = (
        (id="vacuum_S", source=sectors.singlet_source, target=sectors.singlet_target,
            source_levels=levels.singlet_source, target_levels=levels.singlet_target,
            ell=0, c2=0.0, count=2, ordinals=(1, 2)),
        (id="stress", source=sectors.singlet_source, target=sectors.singlet_target,
            source_levels=levels.singlet_source, target_levels=levels.singlet_target,
            ell=2, c2=0.0, count=2, ordinals=(1,)),
        (id="V", source=sectors.phi_source, target=sectors.phi_target,
            source_levels=levels.phi_source, target_levels=levels.phi_target,
            ell=0, c2=2.0, count=1, ordinals=(1,)),
        (id="T_F", source=sectors.tensor_source, target=sectors.tensor_target,
            source_levels=levels.tensor_source, target_levels=levels.tensor_target,
            ell=0, c2=5.0, count=1, ordinals=(1,)),
        (id="T_G", source=sectors.singlet_source, target=sectors.singlet_target,
            source_levels=levels.singlet_source, target_levels=levels.singlet_target,
            ell=0, c2=5.0, count=1, ordinals=(1,)),
        (id="V_G", source=phi00.source, target=phi00.target,
            source_levels=phi00.source_levels, target_levels=phi00.target_levels,
            ell=0, c2=2.0, count=1, ordinals=(1,)),
    )
    projections = Dict{String,Any}()
    states = Dict{String,Any}()
    rows = NamedTuple[]
    for spec in specifications
        full, nested, first_leg = qualify_projection(
            context.selected_terms, spec.source, spec.target,
            spec.source_levels, spec.target_levels, nested_target_states,
            spec.ell, spec.c2; expected_count=spec.count,
            ordinal=first(spec.ordinals), channel=spec.id,
        )
        projections[spec.id] = (full=full, nested=nested)
        for ordinal in spec.ordinals
            leg = if ordinal == first(spec.ordinals)
                first_leg
            else
                mode = full.projected[ordinal]
                vector = zeros(ComplexF64, length(full.source_levels[1].state))
                for (coefficient, raw) in zip(mode.coefficients, full.source_levels)
                    vector .+= coefficient .* raw.state
                end
                merge(first_leg, mode, (
                    state=vector, id=ordinal == 2 ? "S" : spec.id,
                    state_norm_error=abs(real(dot(vector, vector)) - 1),
                ))
            end
            state_id = spec.id == "vacuum_S" ? (ordinal == 1 ? "vacuum" : "S") : spec.id
            states[state_id] = merge(leg, (id=state_id,))
            push!(rows, projection_row(opt.nm, full, states[state_id]))
        end
    end
    return states, projections, rows, phi00
end

function operator_bundle(context, opt)
    microscopic = vector_and_tensor_observables(opt.nm)
    singlet_observables = full_singlet_observables(context, opt)
    singlet_observables.names == ["density_squared", "symplectic_pair_squared"] ||
        throw(DirectBlocker(
            "OPTIONAL_GRADIENT_FORBIDDEN_IN_PRIMARY",
            "primary isolation locks exactly two candidates; run --include-gradient=false",
        ))
    candidates_l0 = [SimplifyTerms(GetComponent(obs, 0.0, 0.0))
        for obs in singlet_observables.candidates]
    candidates_l2 = [SimplifyTerms(GetComponent(obs, 2.0, 0.0))
        for obs in singlet_observables.candidates]
    vector_zero = SimplifyTerms(GetComponent(microscopic.density_zero, 0.0, 0.0))
    vector_plus = SimplifyTerms(GetComponent(microscopic.density_plus, 0.0, 0.0))
    tensor_f = SimplifyTerms(GetComponent(microscopic.tensor_f, 0.0, 0.0))
    tensor_f_dagger = SimplifyTerms(GetComponent(microscopic.tensor_f', 0.0, 0.0))
    tensor_g = SimplifyTerms(GetComponent(microscopic.tensor_g, 0.0, 0.0))
    return (
        microscopic=microscopic, singlet=singlet_observables,
        candidates_l0=candidates_l0, candidates_l2=candidates_l2,
        vector_zero=vector_zero, vector_plus=vector_plus,
        tensor_f=tensor_f, tensor_f_dagger=tensor_f_dagger, tensor_g=tensor_g,
    )
end

function candidate_isolation(context, opt, states, bundle)
    sectors = context.workspace.sectors
    vacuum, singlet, stress = states["vacuum"], states["S"], states["stress"]
    l0_ops = [Operator(sectors.singlet_source.basis, terms)
        for terms in bundle.candidates_l0]
    l2_ops = [Operator(sectors.singlet_source.basis, terms)
        for terms in bundle.candidates_l2]
    stress_response = ComplexF64[
        stress.state' * operator * vacuum.state for operator in l2_ops
    ]
    singlet_response = ComplexF64[
        singlet.state' * operator * vacuum.state for operator in l0_ops
    ]
    action_norms = Float64[]
    vacuum_expectations = Float64[]
    for (l0, l2) in zip(l0_ops, l2_ops)
        expectation = real_checked(vacuum.state' * l0 * vacuum.state, "candidate vacuum")
        push!(vacuum_expectations, expectation)
        centered_action = l0 * vacuum.state - expectation .* vacuum.state
        stress_action = l2 * vacuum.state
        push!(action_norms, sqrt(real(dot(centered_action, centered_action)) +
            real(dot(stress_action, stress_action))))
    end
    hcoeff = bundle.singlet.raw_coefficients
    hstress = dot(hcoeff, stress_response)
    response = CandidateResponse(
        bundle.singlet.names, stress_response, singlet_response,
        action_norms, hstress,
    )
    isolation = isolate_primary_singlet(response; condition_max=opt.max_fit_condition)
    isolated_terms = SimplifyTerms(isolation.beta' * bundle.candidates_l0)
    isolated_l0 = Operator(sectors.singlet_source.basis, isolated_terms)
    v0 = real_checked(vacuum.state' * isolated_l0 * vacuum.state, "isolated vacuum")
    return (
        response=response, isolation=isolation, terms=isolated_terms,
        vacuum_expectation=v0, singlet_operator=isolated_l0,
        l0_ops=l0_ops, l2_ops=l2_ops,
    )
end

function safe_forbidden(label, component, numerator::Function, denominator, normalized_residual)
    try
        value = numerator() / denominator
        tolerance = max(1e-10, 10normalized_residual)
        return (
            channel=label, component=component,
            value_real=real(value), value_imag=imag(value),
            tolerance=tolerance, accepted=abs(value) <= tolerance,
            blocker_code="", detail="",
        )
    catch exception
        return (
            channel=label, component=component,
            value_real=missing, value_imag=missing,
            tolerance=max(1e-10, 10normalized_residual), accepted=false,
            blocker_code="REQUIRED_FORBIDDEN_CHANNEL_UNAVAILABLE",
            detail=sprint(showerror, exception),
        )
    end
end

function structural_forbidden(label, component, proof)
    return (
        channel=label, component=component,
        value_real=0.0, value_imag=0.0, tolerance=0.0, accepted=true,
        blocker_code="", detail=proof,
    )
end

function measure_channels(context, opt, states, bundle, isolated, phi00)
    sectors = context.workspace.sectors
    vacuum, singlet = states["vacuum"], states["S"]
    vector, vector_g = states["V"], states["V_G"]
    tf, tg = states["T_F"], states["T_G"]
    occursin("_P-", sectors.phi_source.tag) || throw(DirectBlocker(
        "PARITY_LABEL_CONTRACT_CHANGED", sectors.phi_source.tag,
    ))
    all(occursin("_P+", sector.tag) for sector in (
        sectors.singlet_source, sectors.tensor_source,
    )) || throw(DirectBlocker(
        "PARITY_LABEL_CONTRACT_CHANGED",
        "expected S/T sectors particle-hole even",
    ))

    nplus = Operator(sectors.singlet_source.basis, sectors.phi_source.basis,
        bundle.vector_plus; red_q=1)
    nzero_tf_to_v = Operator(sectors.tensor_source.basis, sectors.phi_source.basis,
        bundle.vector_zero; red_q=1)
    nzero_vac_to_vg = Operator(
        sectors.singlet_source.basis, phi00.source.basis,
        bundle.vector_zero; red_q=1,
    )
    qf_forward = Operator(sectors.singlet_source.basis, sectors.tensor_source.basis,
        bundle.tensor_f; red_q=0)
    qf_backward = Operator(sectors.tensor_source.basis, sectors.singlet_source.basis,
        bundle.tensor_f_dagger; red_q=0)
    qg_zero = Operator(sectors.singlet_source.basis, bundle.tensor_g)
    qg_tf = Operator(sectors.tensor_source.basis, bundle.tensor_g)
    os_tf = Operator(sectors.tensor_source.basis, isolated.terms)

    vector, zv = phase_bra_positive(vector, nplus, vacuum; label="<V|n+|0>")
    states["V"] = vector
    vector_g, zv_g = phase_bra_positive(
        vector_g, nzero_vac_to_vg, vacuum; label="<V_G|n0|0>",
    )
    states["V_G"] = vector_g
    singlet, vvs_amplitude = phase_ket_positive(singlet, vector, nplus;
        label="<V|n+|S>")
    states["S"] = singlet
    tf, vvt_component = phase_ket_positive(tf, vector, nzero_tf_to_v;
        label="<V|n0|T_F>")
    states["T_F"] = tf
    ztf = tf.state' * qf_forward * vacuum.state
    ztf_back = vacuum.state' * qf_backward * tf.state
    conjugacy_f = abs(ztf - conj(ztf_back)) /
        max(abs(ztf), abs(ztf_back), eps(Float64))
    conjugacy_f <= 1e-8 || throw(DirectBlocker(
        "T_F_FORWARD_BACKWARD_FAILURE", "relative_error=$conjugacy_f",
    ))
    ztg_raw = tg.state' * qg_zero * vacuum.state
    abs(ztg_raw) > 1e-14 || throw(DirectBlocker("ZERO_T_G_NORMALIZER", repr(ztg_raw)))
    phase = conj(ztf / ztg_raw)
    phase /= abs(phase)
    tg = merge(tg, (state=phase .* tg.state,))
    states["T_G"] = tg
    ztg = tg.state' * qg_zero * vacuum.state
    tensor_phase_tie = abs(ztg - ztf) / max(abs(ztg), abs(ztf), eps(Float64))
    tensor_norm_tie = abs(abs(ztg) - abs(ztf)) / max(abs(ztg), abs(ztf), eps(Float64))
    max(tensor_phase_tie, tensor_norm_tie) <= 1e-8 || throw(DirectBlocker(
        "TENSOR_COMPONENT_NORMALIZATION_FAILURE",
        "phase_tie=$tensor_phase_tie norm_tie=$tensor_norm_tie",
    ))

    # Recompute the S responses after canonical VVS phase fixing; no separate
    # phase rescue is allowed here.
    s_response = ComplexF64[
        singlet.state' * operator * vacuum.state for operator in isolated.l0_ops
    ]
    stress_response = ComplexF64[
        states["stress"].state' * operator * vacuum.state for operator in isolated.l2_ops
    ]
    response = CandidateResponse(
        isolated.response.names, stress_response, s_response,
        isolated.response.action_norms,
        dot(bundle.singlet.raw_coefficients, stress_response),
    )
    canonical_isolation = isolate_primary_singlet(response;
        condition_max=opt.max_fit_condition)
    singlet_conjugacy_error = maximum(abs(
        s_response[index] - conj(vacuum.state' * isolated.l0_ops[index] * singlet.state)
    ) / max(abs(s_response[index]), 1.0) for index in eachindex(s_response))
    stress_conjugacy_error = maximum(abs(
        stress_response[index] - conj(vacuum.state' * isolated.l2_ops[index] * states["stress"].state)
    ) / max(abs(stress_response[index]), 1.0) for index in eachindex(stress_response))
    max(singlet_conjugacy_error, stress_conjugacy_error) <= 1e-8 ||
        throw(DirectBlocker(
            "S_CANDIDATE_FORWARD_BACKWARD_FAILURE",
            "S=$singlet_conjugacy_error stress=$stress_conjugacy_error",
        ))
    os_terms = SimplifyTerms(canonical_isolation.beta' * bundle.candidates_l0)
    os_s = Operator(sectors.singlet_source.basis, os_terms)
    os_t = Operator(sectors.tensor_source.basis, os_terms)
    v0 = real_checked(vacuum.state' * os_s * vacuum.state, "common vacuum expectation")
    lambda_sss_sphere = real_checked(singlet.state' * os_s * singlet.state, "SSS") - v0
    lambda_stt_f_sphere = real_checked(tf.state' * os_t * tf.state, "STT F") - v0
    lambda_stt_g_sphere = real_checked(tg.state' * os_s * tg.state, "STT G") - v0
    stt_perm_f = real_checked(singlet.state' * qf_backward * tf.state / ztf, "STT permutation F")
    stt_perm_g = real_checked(singlet.state' * qg_zero * tg.state / ztg, "STT permutation G")
    stt_diagonal_pair_error = abs(lambda_stt_f_sphere - lambda_stt_g_sphere)
    stt_permutation_pair_error = abs(stt_perm_f - stt_perm_g)
    stt_diagonal_mean = (lambda_stt_f_sphere + lambda_stt_g_sphere) / 2
    stt_permutation_mean = (stt_perm_f + stt_perm_g) / 2
    stt_diagonal_permutation_error = abs(stt_diagonal_mean - stt_permutation_mean)
    stt_spread = maximum((lambda_stt_f_sphere, lambda_stt_g_sphere,
        stt_perm_f, stt_perm_g)) - minimum((lambda_stt_f_sphere,
        lambda_stt_g_sphere, stt_perm_f, stt_perm_g))
    stt_consistent = max(stt_diagonal_pair_error, stt_permutation_pair_error,
        stt_diagonal_permutation_error) <= 1e-8

    f_vvs = vvs_amplitude / zv
    f_vvt = sqrt(2) * vvt_component / zv
    abs(f_vvt) > 1e-14 || throw(DirectBlocker("ZERO_VVT_SPHERE_FACTOR", repr(f_vvt)))

    trace_weight = real(paper_ttt_trace_component())
    trace_zero = 3 / sqrt(20)
    ttt_f = ttt_conventions(tf.state' * qg_tf * tf.state, real_checked(ztf, "ZT F"), trace_weight)
    ttt_g = ttt_conventions(tg.state' * qg_zero * tg.state, real_checked(ztg, "ZT G"), trace_zero)
    ttt_spread = abs(ttt_f.trace - ttt_g.trace) /
        max(abs(ttt_f.trace), abs(ttt_g.trace), eps(Float64))

    max_solver_residual = maximum((
        context.summary.max_h_residual,
        maximum(state.k2_subspace_residual for state in values(states)),
    ))
    forbidden = NamedTuple[]
    parity_proof = "exact particle-hole parity: V is P-, S/T are P+; odd V count has no P-even scalar"
    push!(forbidden, structural_forbidden(
        "lambda_VVV", "P(V)^3=-1", parity_proof,
    ))
    push!(forbidden, structural_forbidden(
        "lambda_VSS", "P(V)P(S)^2=-1", parity_proof,
    ))
    push!(forbidden, structural_forbidden(
        "lambda_VST", "P(V)P(S)P(T)=-1", parity_proof,
    ))
    push!(forbidden, structural_forbidden(
        "lambda_VTT", "P(V)P(T)^2=-1", parity_proof,
    ))
    push!(forbidden, safe_forbidden("lambda_SST", "<S|Q_G|S>/ZT_G", () -> begin
        singlet.state' * qg_zero * singlet.state
    end, real_checked(ztg, "ZT G forbidden"), max_solver_residual))

    channel_rows = [
        (observable_id="lambda_VVS", component="<V|n+|S>/ZV",
            sphere_value=f_vvs, over_VVT=f_vvs / f_vvt,
            convention="canonical_vector_response", accepted=true),
        (observable_id="lambda_VVT", component="sqrt(2)<V|n0|T_F>/ZV",
            sphere_value=f_vvt, over_VVT=1.0,
            convention="canonical_tensor_response", accepted=true),
        (observable_id="lambda_SSS", component="<S|OS|S>-<0|OS|0>",
            sphere_value=lambda_sss_sphere, over_VVT=lambda_sss_sphere / f_vvt,
            convention="diagnostic_until_same_OS_STT_permutation_passes",
            accepted=stt_consistent),
        (observable_id="lambda_STT", component="four_component_mean_reported_separately",
            sphere_value=lambda_stt_f_sphere, over_VVT=lambda_stt_f_sphere / f_vvt,
            convention="stress_null_unit_vacuum_to_S", accepted=stt_consistent),
        (observable_id="lambda_TTT_trace", component="FGF",
            sphere_value=ttt_f.trace, over_VVT=ttt_f.trace / f_vvt,
            convention="tr(E_A*E_B*E_C)", accepted=ttt_spread <= 1e-8),
        (observable_id="lambda_TTT_isometric", component="FGF",
            sphere_value=ttt_f.isometric, over_VVT=ttt_f.isometric / f_vvt,
            convention="sqrt(20/27)*trace_CG", accepted=ttt_spread <= 1e-8),
    ]
    component_rows = [
        (observable_id="lambda_STT", component="T_F_diagonal", value=lambda_stt_f_sphere),
        (observable_id="lambda_STT", component="T_G_diagonal", value=lambda_stt_g_sphere),
        (observable_id="lambda_STT", component="S_QF_TF_permutation", value=stt_perm_f),
        (observable_id="lambda_STT", component="S_QG_TG_permutation", value=stt_perm_g),
        (observable_id="lambda_TTT_trace", component="FGF", value=ttt_f.trace),
        (observable_id="lambda_TTT_trace", component="GGG", value=ttt_g.trace),
        (observable_id="lambda_TTT_isometric", component="FGF", value=ttt_f.isometric),
        (observable_id="lambda_TTT_isometric", component="GGG", value=ttt_g.isometric),
    ]
    diagnostics = (
        z_v=zv, z_v_g=zv_g,
        vector_norm_tie_error=abs(zv_g - zv) / max(abs(zv_g), abs(zv), eps(Float64)),
        z_t_f=real_checked(ztf, "ZT F"), z_t_g=real_checked(ztg, "ZT G"),
        tensor_forward_backward_error=conjugacy_f,
        singlet_candidate_forward_backward_error=singlet_conjugacy_error,
        stress_candidate_forward_backward_error=stress_conjugacy_error,
        tensor_phase_tie_error=tensor_phase_tie,
        tensor_norm_tie_error=tensor_norm_tie,
        stt_component_spread=stt_spread,
        stt_diagonal_pair_error=stt_diagonal_pair_error,
        stt_permutation_pair_error=stt_permutation_pair_error,
        stt_diagonal_permutation_error=stt_diagonal_permutation_error,
        ttt_trace_relative_spread=ttt_spread,
        f_vvs=f_vvs, f_vvt=f_vvt,
        isolation=canonical_isolation,
        response=response,
        common_vacuum_expectation=v0,
    )
    return channel_rows, component_rows, forbidden, diagnostics
end

function blocker_row(code, detail)
    return (code=String(code), detail=String(detail), status="BLOCKED")
end

function run_direct(opt, direct)
    opt.nm in 6:9 || throw(DirectBlocker(
        "N_OUT_OF_SCOPE", "direct worker accepts N=6,7,8,9",
    ))
    opt.include_gradient && throw(DirectBlocker(
        "PRIMARY_GRADIENT_FORBIDDEN", "gradient is sensitivity-only in locked v1",
    ))
    ispath(opt.outdir) && error("create-only output exists: $(opt.outdir)")
    parent = dirname(opt.outdir)
    mkpath(parent)
    staging = opt.outdir * ".staging.$(getpid()).$(randstring(8))"
    mkdir(staging)
    started = time_ns()
    files = Dict{String,String}()
    blockers = NamedTuple[]
    status = "BLOCKED"
    try
        opt.nm >= 7 && throw(DirectBlocker(
            "N7_N9_REUSE_V7_ZERO_PLUS_MINIMAL_CHARGED_SHARDS",
            "v7 pair01/07/13 already covers vacuum,S,stress,T_G,phi00 for N7-N9; compute only the minimal new F/V charged sector pairs; redundant direct full ED is out of scope",
        ))
        runopt = merge(opt, (outdir=joinpath(staging, "legacy_context"),))
        context = run(runopt; return_context=true)
        context.summary.model_id == MODEL_ID_DIRECT || throw(DirectBlocker(
            "MODEL_MISMATCH", string(context.summary.model_id),
        ))
        states, _, leg_rows, phi00 = build_and_align_states(
            context, opt, direct.nested_target_states,
        )
        for row in leg_rows
            row.accepted || push!(blockers, blocker_row(
                "EXTERNAL_LEG_GATE_FAILURE", "leg=$(row.leg)",
            ))
        end
        bundle = operator_bundle(context, opt)
        isolated = candidate_isolation(context, opt, states, bundle)
        channel_rows, component_rows, forbidden_rows, diagnostics =
            measure_channels(context, opt, states, bundle, isolated, phi00)
        stt_row = only(filter(row -> row.observable_id == "lambda_STT", channel_rows))
        stt_row.accepted || push!(blockers, blocker_row(
            "PRIMARY_SINGLET_OPERATOR_PERMUTATION_FAILURE",
            "same OS has consistent F/G diagonals and consistent Q_F/Q_G permutations but the diagonal and permutation families disagree; lambda_SSS and lambda_STT remain diagnostic-only",
        ))
        any(!row.accepted && startswith(row.observable_id, "lambda_TTT")
            for row in channel_rows) && push!(blockers, blocker_row(
            "TTT_COMPONENT_FAILURE", "FGF/GGG or trace/isometric mapping disagrees",
        ))
        for row in forbidden_rows
            row.accepted || push!(blockers, blocker_row(
                isempty(row.blocker_code) ? "FORBIDDEN_CHANNEL_NONZERO" : row.blocker_code,
                "$(row.channel): $(row.detail) value=$(row.value_real)+$(row.value_imag)im",
            ))
        end
        isolation_rows = [(
            N=opt.nm,
            beta_density_squared=diagnostics.isolation.beta[1],
            beta_symplectic_pair_squared=diagnostics.isolation.beta[2],
            density_action_norm=diagnostics.response.action_norms[1],
            pairing_action_norm=diagnostics.response.action_norms[2],
            density_stress_response_real=real(diagnostics.response.stress[1]),
            density_stress_response_imag=imag(diagnostics.response.stress[1]),
            pairing_stress_response_real=real(diagnostics.response.stress[2]),
            pairing_stress_response_imag=imag(diagnostics.response.stress[2]),
            density_S_response_real=real(diagnostics.response.singlet[1]),
            density_S_response_imag=imag(diagnostics.response.singlet[1]),
            pairing_S_response_real=real(diagnostics.response.singlet[2]),
            pairing_S_response_imag=imag(diagnostics.response.singlet[2]),
            hamiltonian_stress_response_real=real(diagnostics.response.hamiltonian_stress),
            hamiltonian_stress_response_imag=imag(diagnostics.response.hamiltonian_stress),
            normalized_condition=diagnostics.isolation.condition,
            stress_null_relative_residual=diagnostics.isolation.stress_residual,
            S_normalization_residual=diagnostics.isolation.singlet_residual,
            candidate_rescaling_replay_error=diagnostics.isolation.rescaling_replay_error,
            common_vacuum_expectation=diagnostics.common_vacuum_expectation,
        )]
        diagnostic_rows = [(
            N=opt.nm, ZV=diagnostics.z_v, ZV_G=diagnostics.z_v_g,
            vector_norm_tie_error=diagnostics.vector_norm_tie_error,
            ZT_F=diagnostics.z_t_f,
            ZT_G=diagnostics.z_t_g,
            tensor_forward_backward_error=diagnostics.tensor_forward_backward_error,
            singlet_candidate_forward_backward_error=
                diagnostics.singlet_candidate_forward_backward_error,
            stress_candidate_forward_backward_error=
                diagnostics.stress_candidate_forward_backward_error,
            tensor_phase_tie_error=diagnostics.tensor_phase_tie_error,
            tensor_norm_tie_error=diagnostics.tensor_norm_tie_error,
            STT_component_spread=diagnostics.stt_component_spread,
            STT_diagonal_pair_error=diagnostics.stt_diagonal_pair_error,
            STT_permutation_pair_error=diagnostics.stt_permutation_pair_error,
            STT_diagonal_permutation_error=diagnostics.stt_diagonal_permutation_error,
            TTT_trace_relative_spread=diagnostics.ttt_trace_relative_spread,
            VVS_sphere_factor=diagnostics.f_vvs,
            VVT_sphere_factor=diagnostics.f_vvt,
        )]
        files["leg_qualification.csv"] = csv_body(leg_rows)
        files["singlet_isolation.csv"] = csv_body(isolation_rows)
        files["allowed_channels.csv"] = csv_body(channel_rows)
        files["independent_components.csv"] = csv_body(component_rows)
        files["forbidden_controls.csv"] = csv_body(forbidden_rows)
        files["normalization_diagnostics.csv"] = csv_body(diagnostic_rows)
        status = isempty(blockers) ? "SUCCESS" : "BLOCKED"
    catch exception
        if exception isa DirectBlocker
            push!(blockers, blocker_row(exception.code, exception.detail))
        else
            push!(blockers, blocker_row(
                "UNEXPECTED_SCIENTIFIC_WORKER_ERROR", sprint(showerror, exception, catch_backtrace()),
            ))
        end
        status = "BLOCKED"
    end
    elapsed = (time_ns() - started) / 1e9
    telemetry = [(
        N=opt.nm, pilot=direct.pilot, requested_source_states=opt.nstates,
        requested_target_states=opt.target_nstates,
        nested_target_states=direct.nested_target_states,
        julia_threads=Threads.nthreads(), fuzzified_threads=opt.num_th,
        elapsed_seconds=elapsed, maxrss_bytes=Sys.maxrss(), status=status,
    )]
    provenance = [(
        protocol_id=PROTOCOL_ID, model_id=MODEL_ID_DIRECT, N=opt.nm,
        generated_utc=Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ"),
        worker_source=abspath(@__FILE__), worker_sha256=sha256_file(abspath(@__FILE__)),
        legacy_source=LEGACY_SOURCE, legacy_source_sha256=sha256_file(LEGACY_SOURCE),
        project_root=PROJECT_ROOT, dqcp_source_root=DQCP_SOURCE_ROOT,
        project_toml_sha256=sha256_file(PROJECT_TOML),
        manifest_toml_sha256=sha256_file(MANIFEST_TOML),
        projected_ope_source_sha256=sha256_file(PROJECTED_OPE_SOURCE),
        k_projection_source_sha256=sha256_file(K_PROJECTION_SOURCE),
        cg_source_sha256=sha256_file(CG_SOURCE),
        state_selection="exact_SO5_C2_then_spin_then_K2_then_fixed_H_ordinal",
        target_proximity_used=false, bootstrap_numeric_access=false,
        output_policy="create_only_atomic_publish",
    )]
    files["telemetry.csv"] = csv_body(telemetry)
    files["provenance.csv"] = csv_body(provenance)
    files["blockers.csv"] = csv_body(blockers)
    publish_create_only(opt.outdir, staging, files; status=status)
    return (status=status, blockers=blockers, outdir=opt.outdir)
end

function self_test()
    @assert k2_we_weight(0, 1) == 3
    @assert k2_we_weight(1, 0) == 1
    @assert k2_we_weight(1, 2) == 5 / 2
    q = ComplexF64[0 1; 1 0]
    coefficients, projected_energies = h_diagonalize_accepted_subspace(q, [5.0, 1.0])
    @assert projected_energies == [1.0, 5.0]
    @assert abs2(coefficients[2, 1]) == 1.0
    response = CandidateResponse(
        ["density_squared", "symplectic_pair_squared"],
        ComplexF64[1, 2], ComplexF64[3, 5], [2.0, 4.0], ComplexF64(7),
    )
    result = isolate_primary_singlet(response)
    @assert isapprox(dot(real.(response.stress), result.beta), 0; atol=1e-12)
    @assert isapprox(dot(real.(response.singlet), result.beta), 1; atol=1e-12)
    negative_s = CandidateResponse(
        response.names, response.stress, -response.singlet,
        response.action_norms, response.hamiltonian_stress,
    )
    negative_result = isolate_primary_singlet(negative_s)
    @assert isapprox(dot(real.(negative_s.singlet), negative_result.beta), 1; atol=1e-12)
    ttt = ttt_conventions(ComplexF64(6), 2.0, 3.0)
    @assert ttt.trace == 1.0
    @assert isapprox(ttt.isometric, sqrt(27 / 20))
    println("direct_external_ope_n6_n9 source self-test: PASS")
    return true
end

function main(args=ARGS)
    direct = parse_direct_args(args)
    direct.self_test && return self_test()
    load_backend!()
    opt = parse_cli(direct.base_args)
    result = run_direct(opt, direct)
    println("direct external OPE N=$(opt.nm): $(result.status) -> $(result.outdir)")
    isempty(result.blockers) || foreach(row -> println("  $(row.code): $(row.detail)"), result.blockers)
    return result
end

end # module

abspath(PROGRAM_FILE) == abspath(@__FILE__) && DirectExternalOPEN6N9.main()

