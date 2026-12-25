function _finite_energy_vector(values, label::AbstractString)
    energies = Float64.(values)
    !isempty(energies) || throw(ArgumentError("$label energies must be non-empty"))
    all(isfinite, energies) ||
        throw(ArgumentError("$label energies contain non-finite values"))
    return energies
end

"""Boolean target-by-source mask selecting strictly energy-lowering entries."""
function energy_lowering_mask(target_energies, source_energies;
                              atol::Real=1.0e-10)
    targets = _finite_energy_vector(target_energies, "target")
    sources = _finite_energy_vector(source_energies, "source")
    isfinite(atol) && atol >= 0 ||
        throw(ArgumentError("atol must be finite and non-negative"))
    return BitMatrix([target < source - atol
                      for target in targets, source in sources])
end

"""Apply the energy-lowering mask to a target-by-source transition matrix."""
function lowering_matrix(transition, target_energies, source_energies;
                         atol::Real=1.0e-10)
    targets = _finite_energy_vector(target_energies, "target")
    sources = _finite_energy_vector(source_energies, "source")
    size(transition) == (length(targets), length(sources)) ||
        throw(DimensionMismatch("transition must have target×source dimensions"))
    _finite_matrix(transition) ||
        throw(ArgumentError("transition contains non-finite values"))
    mask = energy_lowering_mask(targets, sources; atol=atol)
    return Matrix(transition) .* mask
end

"""Construct the source-space quadratic operator from one explicit component."""
function k2_operator(lowering; component_factor::Real)
    isfinite(component_factor) && component_factor > 0 ||
        throw(ArgumentError("component_factor must be finite and positive"))
    _finite_matrix(lowering) ||
        throw(ArgumentError("lowering matrix contains non-finite values"))
    matrix = Float64(component_factor) .* (lowering' * lowering)
    return Hermitian((matrix + matrix') / 2)
end

function transition_singular_values(transition)
    _finite_matrix(transition) ||
        throw(ArgumentError("transition contains non-finite values"))
    return svdvals(Matrix(transition))
end

function singular_rank(transition; atol::Real=0.0,
                       rtol::Union{Nothing,Real}=nothing)
    _finite_matrix(transition) ||
        throw(ArgumentError("transition contains non-finite values"))
    isfinite(atol) && atol >= 0 ||
        throw(ArgumentError("atol must be finite and non-negative"))
    values = transition_singular_values(transition)
    scale = isempty(values) ? 0.0 : maximum(values)
    relative = isnothing(rtol) ? max(size(transition)...) * eps(Float64) :
               Float64(rtol)
    isfinite(relative) && relative >= 0 ||
        throw(ArgumentError("rtol must be finite and non-negative"))
    tolerance = max(Float64(atol), relative * max(scale, eps(Float64)))
    return (rank=count(>(tolerance), values), singular_values=values,
            tolerance=tolerance)
end

transition_rank(transition; kwargs...) = singular_rank(transition; kwargs...).rank

"""Check that both computed energy lists extend beyond a requested ceiling."""
function energy_window_coverage(source_energies, target_energies,
                                requested_ceiling::Real;
                                margin::Real=1.0e-8)
    sources = _finite_energy_vector(source_energies, "source")
    targets = _finite_energy_vector(target_energies, "target")
    isfinite(requested_ceiling) ||
        throw(ArgumentError("requested_ceiling must be finite"))
    isfinite(margin) && margin >= 0 ||
        throw(ArgumentError("margin must be finite and non-negative"))
    source_margin = maximum(sources) - Float64(requested_ceiling)
    target_margin = maximum(targets) - Float64(requested_ceiling)
    return (accepted=source_margin > margin && target_margin > margin,
            requested_ceiling=Float64(requested_ceiling),
            source_margin=source_margin, target_margin=target_margin,
            margin=Float64(margin))
end

"""Check separation between the last kept and first discarded quadratic mode."""
function small_k_gap_gate(values, kept_count::Integer;
                          minimum_gap::Real=1.0e-8)
    eigenvalues = Float64.(values)
    all(isfinite, eigenvalues) ||
        throw(ArgumentError("quadratic eigenvalues must be finite"))
    issorted(eigenvalues) ||
        throw(ArgumentError("quadratic eigenvalues must be sorted"))
    isfinite(minimum_gap) && minimum_gap >= 0 ||
        throw(ArgumentError("minimum_gap must be finite and non-negative"))
    kept = Int(kept_count)
    1 <= kept <= length(eigenvalues) ||
        throw(ArgumentError("kept_count lies outside the spectrum"))
    discarded = kept < length(eigenvalues) ? eigenvalues[kept + 1] : Inf
    gap = discarded - eigenvalues[kept]
    return (accepted=kept < length(eigenvalues) && gap > minimum_gap,
            gap=gap, kept_max=eigenvalues[kept], discarded_min=discarded,
            minimum_gap=Float64(minimum_gap))
end

"""Combine threshold, separation, and energy-window evidence."""
function publication_gate(; threshold_count::Integer,
                          requested_states::Integer,
                          total_states::Integer, gap_accepted::Bool,
                          coverage_accepted::Bool)
    requested_states >= 1 ||
        throw(ArgumentError("requested_states must be positive"))
    total_states >= 1 || throw(ArgumentError("total_states must be positive"))
    threshold_ok = threshold_count >= requested_states
    guard_present = threshold_count < total_states
    return (accepted=threshold_ok && guard_present && gap_accepted &&
                     coverage_accepted,
            threshold_accepted=threshold_ok, guard_present=guard_present,
            gap_accepted=gap_accepted,
            coverage_accepted=coverage_accepted)
end

"""Diagonalize a source-space quadratic operator and keep all modes below a threshold."""
function small_k_subspace(k2; threshold::Real, requested_states::Integer,
                          minimum_gap::Real=1.0e-8)
    size(k2, 1) == size(k2, 2) ||
        throw(DimensionMismatch("quadratic operator must be square"))
    _finite_matrix(k2) ||
        throw(ArgumentError("quadratic operator contains non-finite values"))
    isfinite(threshold) && threshold >= 0 ||
        throw(ArgumentError("threshold must be finite and non-negative"))
    requested_states >= 1 ||
        throw(ArgumentError("requested_states must be positive"))
    defect = norm(k2 - k2') / max(norm(k2), 1.0)
    defect <= 2.0e-11 ||
        throw(ArgumentError("quadratic operator is not Hermitian: defect=$defect"))
    decomposition = eigen(Hermitian(Matrix(k2)))
    order = sortperm(real.(decomposition.values))
    values = Float64.(real.(decomposition.values[order]))
    threshold_count = count(<=(threshold), values)
    threshold_count >= requested_states || error(
        "small-mode projection rejected: only $threshold_count modes below " *
        "threshold, need $requested_states")
    threshold_count >= 1 || error("small-mode projection is empty")
    vectors = decomposition.vectors[:, order[1:threshold_count]]
    gap = small_k_gap_gate(values, threshold_count; minimum_gap=minimum_gap)
    return (vectors=vectors, projector=vectors * vectors',
            eigenvalues=values, dimension=threshold_count,
            threshold_count=threshold_count, threshold=Float64(threshold),
            gap=gap)
end

"""Diagonalize energy in a subspace and report basis-space variances."""
function projected_energies(source_energies, subspace;
                            energy_offset::Real=0.0)
    energies = _finite_energy_vector(source_energies, "source")
    size(subspace, 1) == length(energies) ||
        throw(DimensionMismatch("subspace rows must match source energies"))
    size(subspace, 2) >= 1 || throw(ArgumentError("subspace must be non-empty"))
    _finite_matrix(subspace) ||
        throw(ArgumentError("subspace contains non-finite values"))
    isfinite(energy_offset) || throw(ArgumentError("energy_offset must be finite"))
    gram_defect = norm(subspace' * subspace - I) /
                  max(norm(subspace' * subspace), 1.0)
    gram_defect <= 1.0e-10 ||
        throw(ArgumentError("subspace columns are not orthonormal: defect=$gram_defect"))
    shifted = energies .- Float64(energy_offset)
    diagonal = Diagonal(shifted)
    effective = Hermitian((subspace' * diagonal * subspace +
                           subspace' * diagonal' * subspace) / 2)
    decomposition = eigen(effective)
    order = sortperm(real.(decomposition.values))
    coefficients = subspace * decomposition.vectors[:, order]
    projected = Float64.(real.(decomposition.values[order]))
    variances = [max(real(coefficients[:, i]' * diagonal * diagonal *
                          coefficients[:, i]) - projected[i]^2, 0.0)
                 for i in axes(coefficients, 2)]
    invariance_defect = norm((I - subspace * subspace') * diagonal * subspace) /
                        max(norm(diagonal * subspace), eps(Float64))
    return (energies=projected .+ Float64(energy_offset),
            shifted_energies=projected, variances=variances,
            coefficients=coefficients,
            invariance_defect=invariance_defect,
            gram_defect=gram_defect)
end

"""Run the complete reusable target-by-source small-mode algebra.

`component_factor` is required: the core never assumes a model's rotational
component multiplicity.
"""
function analyze_small_k(transition, target_energies, source_energies;
                         component_factor::Real, threshold::Real,
                         requested_states::Integer,
                         energy_atol::Real=1.0e-10,
                         minimum_gap::Real=1.0e-8,
                         requested_ceiling::Union{Nothing,Real}=nothing,
                         coverage_margin::Real=1.0e-8,
                         energy_offset::Real=0.0)
    targets = _finite_energy_vector(target_energies, "target")
    sources = _finite_energy_vector(source_energies, "source")
    mask = energy_lowering_mask(targets, sources; atol=energy_atol)
    lowering = lowering_matrix(transition, targets, sources; atol=energy_atol)
    rank_report = singular_rank(lowering)
    k2 = k2_operator(lowering; component_factor=component_factor)
    subspace = small_k_subspace(
        k2; threshold=threshold, requested_states=requested_states,
        minimum_gap=minimum_gap)
    projected = projected_energies(
        sources, subspace.vectors; energy_offset=energy_offset)
    coverage = isnothing(requested_ceiling) ?
        (accepted=false, requested_ceiling=nothing,
         source_margin=NaN, target_margin=NaN,
         margin=Float64(coverage_margin)) :
        energy_window_coverage(sources, targets, requested_ceiling;
                               margin=coverage_margin)
    publication = publication_gate(
        threshold_count=subspace.threshold_count,
        requested_states=requested_states,
        total_states=length(sources),
        gap_accepted=subspace.gap.accepted,
        coverage_accepted=coverage.accepted)
    return (lowering_matrix=lowering, energy_lowering_mask=mask,
            k2=k2, k2_eigenvalues=subspace.eigenvalues,
            small_k_projector=subspace.projector,
            threshold_projector=subspace.projector,
            # Compatibility alias for the established analysis artifact schema.
            primary_projector=subspace.projector,
            projection_dimension=subspace.dimension,
            threshold_dimension=subspace.threshold_count,
            projected_energies=projected.energies,
            projected_energy_variances=projected.variances,
            projected_coefficients=projected.coefficients,
            primary_invariance_defect=projected.invariance_defect,
            lambda_singular_values=rank_report.singular_values,
            lambda_rank=rank_report.rank,
            lambda_rank_tolerance=rank_report.tolerance,
            k2_kept_max=subspace.gap.kept_max,
            k2_discarded_min=subspace.gap.discarded_min,
            k2_gap=subspace.gap.gap,
            gap_accepted=subspace.gap.accepted,
            window_covered=coverage.accepted,
            coverage=coverage,
            publication_accepted=publication.accepted,
            publication=publication,
            component_factor=Float64(component_factor))
end

small_k_projection(args...; kwargs...) = analyze_small_k(args...; kwargs...)
