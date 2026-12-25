module LegacyQ11JointRefinement

using LinearAlgebra
using SHA

const REFINEMENT_VERSION = "legacy-q11-joint-degenerate-polar-ritz/v1"
const EVIDENCE_SCHEMA_VERSION = "legacy-q11-joint-refinement-evidence/v1"
const MAX_CLUSTER_CONDITION = inv(sqrt(eps(Float64)))

sha256_file(path::AbstractString) = open(path, "r") do io
    lowercase(bytes2hex(SHA.sha256(io)))
end

function vector_sha256(vector::AbstractVector)
    data = Float64.(vector)
    bytes = collect(reinterpret(UInt8, data))
    lowercase(bytes2hex(SHA.sha256(bytes)))
end

function _action(apply_operator::Function, vector::Vector{Float64}, name::AbstractString)
    result = Float64.(apply_operator(vector))
    length(result) == length(vector) || error("$name action changed the vector dimension")
    all(isfinite, result) || error("$name action returned non-finite entries")
    result
end

function _measure(vector::AbstractVector, energy::Real,
                  apply_h::Function, apply_l2::Function, apply_c2::Function)
    v = Float64.(vector)
    all(isfinite, v) || error("q11 refinement input vector contains non-finite entries")
    state_norm = norm(v)
    isfinite(state_norm) && state_norm > 0 || error("q11 refinement input vector has invalid norm")
    e = Float64(energy)
    isfinite(e) || error("q11 refinement energy is non-finite")
    hv = _action(apply_h, v, "H")
    l2v = _action(apply_l2, v, "L2")
    c2v = _action(apply_c2, v, "C2")
    l2 = real(dot(v, l2v))
    c2 = real(dot(v, c2v))
    isfinite(l2) && isfinite(c2) || error("q11 refinement produced a non-finite label expectation")
    return (; vector=v, energy=e, vector_norm=state_norm, l2, c2,
        h_residual=norm(hv - e * v) / max(norm(hv), abs(e), 1.0),
        l2_residual=norm(l2v - l2 * v),
        c2_residual=norm(c2v - c2 * v))
end

function _validated_label(ell_value::Real, l2::Real, c2::Real;
                          l2_label_tol::Real, c2_label_tol::Real)
    ell = Int(ell_value)
    ell >= 0 || error("q11 refinement cannot repair an unlabelled L2 state")
    l2_label = ell * (ell + 1)
    abs(Float64(l2) - l2_label) <= l2_label_tol || error(
        "q11 refinement input has L2=$(l2), inconsistent with ell=$ell",
    )
    c2_label = round(Int, Float64(c2))
    abs(Float64(c2) - c2_label) <= c2_label_tol || error(
        "q11 refinement input has non-integral C2=$(c2)",
    )
    return (ell, l2_label, c2_label)
end

function _check_diagnostics(measurement, label, index::Int;
                            h_residual_tol::Real, l2_residual_tol::Real,
                            c2_residual_tol::Real, vector_norm_tol::Real,
                            l2_label_tol::Real, c2_label_tol::Real)
    all(isfinite, (measurement.energy, measurement.vector_norm,
        measurement.l2, measurement.c2, measurement.h_residual,
        measurement.l2_residual, measurement.c2_residual)) || error(
        "q11 state $index has non-finite full-action diagnostics",
    )
    abs(measurement.vector_norm - 1.0) <= vector_norm_tol || error(
        "q11 state $index norm deviation $(abs(measurement.vector_norm - 1.0)) exceeds $vector_norm_tol",
    )
    measurement.h_residual <= h_residual_tol || error(
        "q11 state $index full-H residual $(measurement.h_residual) exceeds $h_residual_tol",
    )
    measurement.l2_residual <= l2_residual_tol || error(
        "q11 state $index full-L2 residual $(measurement.l2_residual) exceeds $l2_residual_tol",
    )
    measurement.c2_residual <= c2_residual_tol || error(
        "q11 state $index full-C2 residual $(measurement.c2_residual) exceeds $c2_residual_tol",
    )
    _validated_label(label[1], measurement.l2, measurement.c2;
        l2_label_tol, c2_label_tol) == label || error(
        "q11 state $index changed its joint (ell,L2,C2) labels",
    )
    nothing
end

function _energy_clusters(energies::AbstractVector{<:Real}, tolerance::Real)
    tolerance >= 0 && isfinite(tolerance) || throw(ArgumentError("energy cluster tolerance must be finite and non-negative"))
    clusters = Vector{Vector{Int}}()
    for index in eachindex(energies)
        if isempty(clusters) || abs(energies[index] - energies[first(clusters[end])]) > tolerance
            push!(clusters, [index])
        else
            push!(clusters[end], index)
        end
    end
    clusters
end

function _gram_metrics(vectors::AbstractMatrix)
    gram_difference = vectors' * vectors - I
    return (; gram=Matrix(gram_difference + I),
        max_abs_deviation=maximum(abs, gram_difference),
        frobenius_defect=norm(gram_difference))
end

function _check_cross_label_overlaps(gram::AbstractMatrix, labels, tolerance::Real, phase::AbstractString)
    for i in axes(gram, 1), j in (i + 1):size(gram, 2)
        labels[i] == labels[j] && continue
        overlap = abs(gram[i, j])
        overlap <= tolerance || error(
            "$phase q11 states $i and $j overlap across different (ell,L2,C2) labels: $overlap > $tolerance",
        )
    end
    nothing
end

function _apply_to_columns(apply_operator::Function, vectors::AbstractMatrix, name::AbstractString)
    columns = Vector{Vector{Float64}}(undef, size(vectors, 2))
    for j in axes(vectors, 2)
        columns[j] = _action(apply_operator, Vector{Float64}(view(vectors, :, j)), name)
    end
    hcat(columns...)
end

function _polar_ritz(vectors::AbstractMatrix, energies::AbstractVector{<:Real},
                     apply_h::Function, source_indices::Vector{Int}, cluster_index::Int,
                     energy_cluster_tol::Real)
    decomposition = svd(Matrix{Float64}(vectors); full=false)
    singular_values = Float64.(decomposition.S)
    isempty(singular_values) && error("q11 joint cluster $cluster_index has no singular values")
    sigma_max = maximum(singular_values)
    rank_tolerance_relative = max(size(vectors)...) * eps(Float64)
    rank_tolerance = rank_tolerance_relative * sigma_max
    numerical_rank = count(value -> value > rank_tolerance, singular_values)
    requested_rank = size(vectors, 2)
    numerical_rank == requested_rank || error(
        "q11 joint cluster $cluster_index lost rank: rank=$numerical_rank requested=$requested_rank singular_values=$singular_values",
    )
    condition_number = sigma_max / minimum(singular_values)
    isfinite(condition_number) && condition_number <= MAX_CLUSTER_CONDITION || error(
        "q11 joint cluster $cluster_index is too ill-conditioned: condition=$condition_number limit=$MAX_CLUSTER_CONDITION",
    )

    polar_basis = decomposition.U * decomposition.Vt
    hpolar = _apply_to_columns(apply_h, polar_basis, "H")
    compressed_h = polar_basis' * hpolar
    compressed_h = Hermitian((compressed_h + compressed_h') / 2)
    ritz = eigen(compressed_h)
    ritz_values = Float64.(real.(ritz.values))
    energy_shifts = sort(ritz_values) .- sort(Float64.(energies))
    maximum(abs, energy_shifts) <= energy_cluster_tol || error(
        "q11 joint cluster $cluster_index Ritz energies drifted from the source spectrum by $(maximum(abs, energy_shifts)) > $energy_cluster_tol",
    )
    ritz_vectors = polar_basis * ritz.vectors
    maximum(abs, imag.(ritz_vectors)) <= 1e-12 || error(
        "q11 joint cluster $cluster_index produced complex Ritz vectors in the real legacy basis",
    )
    return (; vectors=Float64.(real.(ritz_vectors)), energies=ritz_values,
        singular_values, numerical_rank, requested_rank, condition_number,
        rank_tolerance_relative, max_condition_number=MAX_CLUSTER_CONDITION,
        source_indices, cluster_index, energy_shifts,
        max_energy_shift=maximum(abs, energy_shifts),
        energy_cluster_tol=Float64(energy_cluster_tol))
end

function _window_evidence(energies::AbstractVector{<:Real}, target_states::Int,
                          minimum_guard_states::Int, tolerance::Real)
    length(energies) > target_states || error(
        "q11 export needs states beyond its $target_states-state published window",
    )
    length(energies) - target_states >= minimum_guard_states || error(
        "q11 export has fewer than $minimum_guard_states guard states beyond its $target_states-state window",
    )
    1 <= target_states < length(energies) || throw(ArgumentError("invalid q11 target-state count"))
    gap = Float64(energies[target_states + 1] - energies[target_states])
    gap > tolerance || error(
        "q11 target window is incomplete: states $target_states and $(target_states + 1) remain in the same energy cluster (gap=$gap tolerance=$tolerance)",
    )
    cluster_start = target_states
    while cluster_start > 1 && abs(energies[cluster_start] - energies[cluster_start - 1]) <= tolerance
        cluster_start -= 1
    end
    boundary_cluster_size = target_states - cluster_start + 1
    guard_count = length(energies) - target_states
    guard_count >= minimum_guard_states || error("q11 target window has insufficient guards")
    tail_cluster = last(_energy_clusters(energies, tolerance))
    tail_touches_cluster = length(tail_cluster) > 1
    return (; target_states, solver_requested_states=length(energies),
        boundary_cluster_start=cluster_start,
        boundary_cluster_end=target_states,
        boundary_cluster_size,
        boundary_gap_40_41=gap,
        boundary_energy_cluster_tol=Float64(tolerance),
        guards_after_boundary_cluster=guard_count,
        boundary_verified=true,
        oversample_tail_completeness="not_assessed_beyond_requested_states",
        oversample_tail_observed_cluster_start=first(tail_cluster),
        oversample_tail_observed_cluster_size=length(tail_cluster),
        oversample_tail_observed_cluster_touches_last=tail_touches_cluster)
end

"""Refine only closed, same-label energy clusters; remeasure full H/L2/C2 on all vectors.

`apply_h`, `apply_l2`, and `apply_c2` must apply the complete legacy operators in
the original global M=0 basis. The last observed energy cluster is left unchanged
because no state beyond the oversampled request is available to prove its closure.
"""
function refine_sector(levels, apply_h::Function, apply_l2::Function, apply_c2::Function;
                       target_states::Integer=40, minimum_guard_states::Integer=2,
                       energy_cluster_tol::Real=1e-8,
                       l2_label_tol::Real=1e-8, c2_label_tol::Real=1e-8,
                       h_residual_tol::Real=1e-7, l2_residual_tol::Real=5e-7,
                       c2_residual_tol::Real=5e-7, gram_tol::Real=1e-8,
                       vector_norm_tol::Real=1e-8)
    isempty(levels) && throw(ArgumentError("q11 refinement requires at least one state"))
    ordered = sort(collect(levels); by=level -> Float64(level.energy))
    nstates = length(ordered)
    Int(target_states) + Int(minimum_guard_states) <= nstates || error(
        "q11 solver returned $nstates states; target $(target_states) needs at least $minimum_guard_states guards",
    )
    all(isfinite(Float64(level.energy)) for level in ordered) || error("q11 input energies are non-finite")
    energies = Float64[level.energy for level in ordered]
    issorted(energies) || error("q11 input levels are not sorted by energy")
    pre_window = _window_evidence(energies, Int(target_states),
        Int(minimum_guard_states), energy_cluster_tol)

    raw_vectors = [Float64.(level.state) for level in ordered]
    all(length(vector) == length(first(raw_vectors)) for vector in raw_vectors) ||
        error("q11 input vectors have inconsistent basis dimensions")
    pre_measurements = [_measure(raw_vectors[i], energies[i], apply_h, apply_l2, apply_c2)
        for i in 1:nstates]
    labels = [_validated_label(ordered[i].ell, pre_measurements[i].l2,
        pre_measurements[i].c2; l2_label_tol, c2_label_tol) for i in 1:nstates]
    for i in 1:nstates
        _check_diagnostics(pre_measurements[i], labels[i], i;
            h_residual_tol, l2_residual_tol, c2_residual_tol, vector_norm_tol,
            l2_label_tol, c2_label_tol)
    end

    pre_matrix = hcat(raw_vectors...)
    pre_gram_metrics = _gram_metrics(pre_matrix)
    _check_cross_label_overlaps(pre_gram_metrics.gram, labels, gram_tol, "pre-refinement")

    candidates = NamedTuple[]
    cluster_records = NamedTuple[]
    energy_groups = _energy_clusters(energies, energy_cluster_tol)
    cluster_index = 0
    for energy_group in energy_groups
        is_unclosed_tail_group = last(energy_group) == nstates
        tail_span_is_guard_only = is_unclosed_tail_group && first(energy_group) > target_states
        label_groups = Dict{NTuple{3,Int},Vector{Int}}()
        for state_index in energy_group
            push!(get!(label_groups, labels[state_index], Int[]), state_index)
        end
        for (label, indices) in sort(collect(label_groups); by=pair -> first(pair.second))
            cluster_index += 1
            source_energies = energies[indices]
            if length(indices) == 1
                index = only(indices)
                push!(candidates, (; energy=energies[index], vector=raw_vectors[index],
                    label, source_indices=indices, cluster_index))
                push!(cluster_records, (; cluster_index, indices, label,
                    singular_values=[pre_measurements[index].vector_norm],
                    numerical_rank=1, requested_rank=1, condition_number=1.0,
                    ritz_energies=copy(source_energies),
                    status=is_unclosed_tail_group ?
                        "singleton_tail_completeness_not_assessed" : "singleton_no_rotation"))
            else
                result = _polar_ritz(hcat((raw_vectors[i] for i in indices)...),
                    source_energies, apply_h, indices, cluster_index, energy_cluster_tol)
                for column in eachindex(result.energies)
                    push!(candidates, (; energy=result.energies[column],
                        vector=Vector{Float64}(result.vectors[:, column]), label,
                        source_indices=indices, cluster_index))
                end
                push!(cluster_records, (; cluster_index, indices, label,
                    singular_values=result.singular_values,
                    numerical_rank=result.numerical_rank,
                    requested_rank=result.requested_rank,
                    condition_number=result.condition_number,
                    rank_tolerance_relative=result.rank_tolerance_relative,
                    max_condition_number=result.max_condition_number,
                    energy_shifts=result.energy_shifts,
                    max_energy_shift=result.max_energy_shift,
                    energy_cluster_tol=result.energy_cluster_tol,
                    ritz_energies=result.energies,
                    status=tail_span_is_guard_only ?
                        "polar_orthogonalized_tail_span_completeness_not_assessed" :
                        "polar_orthogonalized_and_ritz"))
            end
        end
    end
    length(candidates) == nstates || error("q11 refinement changed the requested state multiplicity")
    sort!(candidates; by=candidate -> (candidate.energy, first(candidate.source_indices), candidate.cluster_index))

    post_measurements = [_measure(candidates[i].vector, candidates[i].energy,
        apply_h, apply_l2, apply_c2) for i in 1:nstates]
    post_labels = NTuple{3,Int}[candidates[i].label for i in 1:nstates]
    post_matrix = hcat((measurement.vector for measurement in post_measurements)...)
    post_gram_metrics = _gram_metrics(post_matrix)
    _check_cross_label_overlaps(post_gram_metrics.gram, post_labels, gram_tol, "post-refinement")
    post_gram_metrics.max_abs_deviation <= gram_tol || error(
        "q11 post-refinement full 48-state Gram max-entry defect $(post_gram_metrics.max_abs_deviation) exceeds $gram_tol",
    )
    post_gram_metrics.frobenius_defect <= gram_tol || error(
        "q11 post-refinement full 48-state Gram Frobenius defect $(post_gram_metrics.frobenius_defect) exceeds $gram_tol",
    )

    refined_levels = NamedTuple[]
    for i in 1:nstates
        candidate = candidates[i]
        measurement = post_measurements[i]
        _check_diagnostics(measurement, candidate.label, i;
            h_residual_tol, l2_residual_tol, c2_residual_tol, vector_norm_tol,
            l2_label_tol, c2_label_tol)
        push!(refined_levels, (
            index=i,
            source_indices=copy(candidate.source_indices),
            refinement_cluster_index=candidate.cluster_index,
            energy=Float64(candidate.energy),
            state=measurement.vector,
            ell=candidate.label[1],
            l2=measurement.l2,
            c2=measurement.c2,
            c2_label=candidate.label[3],
            h_residual=measurement.h_residual,
            l2_residual=measurement.l2_residual,
            c2_residual=measurement.c2_residual,
            vector_norm=measurement.vector_norm,
        ))
    end
    window = _window_evidence(getfield.(refined_levels, :energy), Int(target_states),
        Int(minimum_guard_states), energy_cluster_tol)

    pre_state_evidence = [(
        index=i, energy=pre_measurements[i].energy,
        ell=labels[i][1], l2_label=labels[i][2], c2_label=labels[i][3],
        l2=pre_measurements[i].l2, c2=pre_measurements[i].c2,
        h_residual=pre_measurements[i].h_residual,
        l2_residual=pre_measurements[i].l2_residual,
        c2_residual=pre_measurements[i].c2_residual,
        vector_norm=pre_measurements[i].vector_norm,
        vector_sha256=vector_sha256(pre_measurements[i].vector),
    ) for i in 1:nstates]
    post_state_evidence = [(
        index=i, source_indices=refined_levels[i].source_indices,
        refinement_cluster_index=refined_levels[i].refinement_cluster_index,
        energy=refined_levels[i].energy, ell=refined_levels[i].ell,
        l2_label=refined_levels[i].ell * (refined_levels[i].ell + 1),
        c2_label=refined_levels[i].c2_label,
        l2=refined_levels[i].l2, c2=refined_levels[i].c2,
        h_residual=refined_levels[i].h_residual,
        l2_residual=refined_levels[i].l2_residual,
        c2_residual=refined_levels[i].c2_residual,
        vector_norm=refined_levels[i].vector_norm,
        vector_sha256=vector_sha256(refined_levels[i].state),
    ) for i in 1:nstates]
    evidence = (
        schema_version=EVIDENCE_SCHEMA_VERSION,
        refinement_version=REFINEMENT_VERSION,
        pre_target_window=pre_window,
        target_window=window,
        pre=(states=pre_state_evidence,
            full_gram=pre_gram_metrics.gram,
            full_gram_max_abs_deviation=pre_gram_metrics.max_abs_deviation,
            full_gram_frobenius_defect=pre_gram_metrics.frobenius_defect),
        post=(states=post_state_evidence,
            full_gram=post_gram_metrics.gram,
            full_gram_max_abs_deviation=post_gram_metrics.max_abs_deviation,
            full_gram_frobenius_defect=post_gram_metrics.frobenius_defect),
        clusters=cluster_records,
        numerical_rank_policy=(
            relative_tolerance="max(matrix_dimensions)*eps(Float64)",
            maximum_condition_number=MAX_CLUSTER_CONDITION,
            rank_loss_action="fail_closed",
        ),
    )
    return (; levels=refined_levels,
        guard_levels=refined_levels[Int(target_states)+1:end],
        target_levels=refined_levels[1:Int(target_states)],
        window,
        pre_full_gram_max_abs_deviation=pre_gram_metrics.max_abs_deviation,
        pre_full_gram_frobenius_defect=pre_gram_metrics.frobenius_defect,
        post_full_gram_max_abs_deviation=post_gram_metrics.max_abs_deviation,
        post_full_gram_frobenius_defect=post_gram_metrics.frobenius_defect,
        evidence)
end

end # module LegacyQ11JointRefinement
