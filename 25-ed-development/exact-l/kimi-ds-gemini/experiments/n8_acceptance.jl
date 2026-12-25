"""Single source of truth for N=8 physics acceptance thresholds and row matching."""

const N8_PHYSICS_ACCEPTANCE_SCHEMA = "n8-physical-acceptance/v1"

Base.@kwdef struct N8PhysicsAcceptanceConfig
    h_residual_tol::Float64 = 2e-7
    l2_residual_tol::Float64 = 5e-7
    c2_residual_tol::Float64 = 5e-7
    gram_tol::Float64 = 1e-8
    energy_match_tol::Float64 = 1e-8
    l2_match_tol::Float64 = 1e-8
    c2_match_tol::Float64 = 1e-8
    casimir_label_tol::Float64 = 1e-8
    energy_cluster_tol::Float64 = 1e-8
    source_atlas_h_residual_tol::Float64 = 2e-7
    source_q11_h_residual_tol::Float64 = 1e-7
    source_l2_residual_tol::Float64 = 5e-7
    source_c2_residual_tol::Float64 = 5e-7
    source_vector_norm_tol::Float64 = 1e-8
end

const N8_PHYSICS_ACCEPTANCE = N8PhysicsAcceptanceConfig()

function n8_acceptance_thresholds(config::N8PhysicsAcceptanceConfig=N8_PHYSICS_ACCEPTANCE)
    Dict{String,Any}(
        "current_H_residual" => config.h_residual_tol,
        "current_L2_residual" => config.l2_residual_tol,
        "current_C2_full_action_residual" => config.c2_residual_tol,
        "current_Gram_defect" => config.gram_tol,
        "energy_row_match" => config.energy_match_tol,
        "L2_row_match" => config.l2_match_tol,
        "C2_row_match" => config.c2_match_tol,
        "Casimir_label" => config.casimir_label_tol,
        "energy_cluster" => config.energy_cluster_tol,
        "legacy_Atlas_H_residual" => config.source_atlas_h_residual_tol,
        "legacy_q11_H_residual" => config.source_q11_h_residual_tol,
        "legacy_L2_residual" => config.source_l2_residual_tol,
        "legacy_C2_residual" => config.source_c2_residual_tol,
        "legacy_vector_norm_error" => config.source_vector_norm_tol)
end

function n8_casimir_label(value::Real;
        config::N8PhysicsAcceptanceConfig=N8_PHYSICS_ACCEPTANCE)
    c2_value = Float64(value)
    isfinite(c2_value) || throw(ArgumentError("Casimir label input must be finite"))
    label = round(Int, c2_value)
    abs(c2_value - label) <= config.casimir_label_tol ||
        throw(ArgumentError("Casimir value $c2_value is outside the label tolerance"))
    label
end

n8_acceptance_record(config::N8PhysicsAcceptanceConfig=N8_PHYSICS_ACCEPTANCE) =
    Dict{String,Any}(
        "physics_acceptance_schema" => N8_PHYSICS_ACCEPTANCE_SCHEMA,
        "physics_acceptance_thresholds" => n8_acceptance_thresholds(config),
        "physics_acceptance_L2_action_status" => "not_measured",
        "physics_acceptance_L2_residual_scope" =>
            "No independent raw-basis L2 action witness is wired into the N=8 runners; exact-L ell*(ell+1) labels are compared, but this is not a measured action residual.",
        "physics_acceptance_full_gate_status" =>
            "blocked_missing_independent_L2_action_witness",
        "physics_acceptance_full_gate_blocker" =>
            "Complete N=8 physical acceptance and N=10 readiness require an independent raw-basis L2 action witness for the retained states.")

"""
Build the exact-signature compatibility graph and return a deterministic
maximum-cardinality bipartite matching plus edge/state diagnostics. Only
finite E/L2/C2 values can form an eligible edge.
"""
function n8_maximum_bipartite_match(old_states, new_states;
        old_signature, new_signature, old_energy, new_energy,
        old_l2, new_l2, old_c2, new_c2,
        old_cluster=ones(Int, length(old_states)),
        new_cluster=ones(Int, length(new_states)),
        old_id=(index, state) -> index,
        new_id=(index, state) -> index,
        config::N8PhysicsAcceptanceConfig=N8_PHYSICS_ACCEPTANCE)
    length(old_cluster) == length(old_states) ||
        throw(ArgumentError("old cluster labels must align with old states"))
    length(new_cluster) == length(new_states) ||
        throw(ArgumentError("new cluster labels must align with new states"))

    old_signature_count = zeros(Int, length(old_states))
    new_signature_count = zeros(Int, length(new_states))
    old_reasons = [String[] for _ in eachindex(old_states)]
    new_reasons = [String[] for _ in eachindex(new_states)]
    candidates_by_old = [Int[] for _ in eachindex(old_states)]
    candidates_by_new = [Int[] for _ in eachindex(new_states)]
    candidate_edges = Dict{String,Any}[]

    for old_index in eachindex(old_states)
        old_state = old_states[old_index]
        for new_index in eachindex(new_states)
            new_state = new_states[new_index]
            old_signature(old_state) == new_signature(new_state) || continue
            old_signature_count[old_index] += 1
            new_signature_count[new_index] += 1

            old_e = Float64(old_energy(old_state))
            new_e = Float64(new_energy(new_state))
            old_l = Float64(old_l2(old_state))
            new_l = Float64(new_l2(new_state))
            old_c = Float64(old_c2(old_state))
            new_c = Float64(new_c2(new_state))
            energy_difference = abs(old_e - new_e)
            l2_difference = abs(old_l - new_l)
            c2_difference = abs(old_c - new_c)
            finite_values = all(isfinite, (old_e, new_e, old_l, new_l, old_c, new_c))
            reasons = String[]
            if !finite_values
                push!(reasons, "nonfinite_comparison_value")
            else
                energy_difference <= config.energy_match_tol ||
                    push!(reasons, "energy_difference_exceeds_tolerance")
                l2_difference <= config.l2_match_tol ||
                    push!(reasons, "L2_difference_exceeds_tolerance")
                c2_difference <= config.c2_match_tol ||
                    push!(reasons, "C2_difference_exceeds_tolerance")
            end
            old_cluster[old_index] == new_cluster[new_index] ||
                push!(reasons, "energy_cluster_index_mismatch")
            eligible = isempty(reasons)
            push!(candidate_edges, Dict{String,Any}(
                "legacy_position" => old_index,
                "legacy_state_id" => string(old_id(old_index, old_state)),
                "computed_position" => new_index,
                "computed_state_id" => string(new_id(new_index, new_state)),
                "legacy_cluster_index" => old_cluster[old_index],
                "computed_cluster_index" => new_cluster[new_index],
                "legacy_energy" => old_e, "computed_energy" => new_e,
                "energy_difference" => energy_difference,
                "legacy_L2" => old_l, "computed_L2" => new_l,
                "L2_difference" => l2_difference,
                "legacy_C2" => old_c, "computed_C2" => new_c,
                "C2_difference" => c2_difference,
                "candidate_status" => eligible ? "eligible" : "rejected",
                "failure_reason" => join(reasons, ";")))
            if eligible
                push!(candidates_by_old[old_index], new_index)
                push!(candidates_by_new[new_index], old_index)
            else
                append!(old_reasons[old_index], reasons)
                append!(new_reasons[new_index], reasons)
            end
        end
    end

    # Deterministic augmenting-path matching. Traversal order follows the
    # supplied state order and candidate indices; maximum cardinality (and
    # therefore perfect-match existence) is independent of that order.
    matched_old_for_new = zeros(Int, length(new_states))
    function augment(old_index::Int, seen_new::BitVector)
        for new_index in candidates_by_old[old_index]
            seen_new[new_index] && continue
            seen_new[new_index] = true
            incumbent = matched_old_for_new[new_index]
            if incumbent == 0 || augment(incumbent, seen_new)
                matched_old_for_new[new_index] = old_index
                return true
            end
        end
        false
    end
    for old_index in eachindex(old_states)
        augment(old_index, falses(length(new_states)))
    end

    matches = Tuple{Int,Int}[]
    matched_old = falses(length(old_states))
    for new_index in eachindex(new_states)
        old_index = matched_old_for_new[new_index]
        if old_index != 0
            push!(matches, (old_index, new_index))
            matched_old[old_index] = true
        end
    end
    sort!(matches; by=first)
    unmatched_old = findall(.!matched_old)
    unmatched_new = findall(==(0), matched_old_for_new)

    failures = Dict{String,Any}[]
    for old_index in unmatched_old
        eligible_count = length(candidates_by_old[old_index])
        reason = if old_signature_count[old_index] == 0
            "no_strict_physical_signature_candidate"
        elseif eligible_count == 0
            isempty(old_reasons[old_index]) ? "no_eligible_candidate_edge" :
                join(sort!(unique!(old_reasons[old_index])), ";")
        else
            "eligible_edges_but_no_complete_bijection"
        end
        push!(failures, Dict{String,Any}(
            "failure_side" => "legacy", "state_position" => old_index,
            "state_id" => string(old_id(old_index, old_states[old_index])),
            "strict_signature_candidate_count" => old_signature_count[old_index],
            "eligible_edge_count" => eligible_count, "failure_reason" => reason))
    end
    for new_index in unmatched_new
        eligible_count = length(candidates_by_new[new_index])
        reason = if new_signature_count[new_index] == 0
            "no_strict_physical_signature_candidate"
        elseif eligible_count == 0
            isempty(new_reasons[new_index]) ? "no_eligible_candidate_edge" :
                join(sort!(unique!(new_reasons[new_index])), ";")
        else
            "eligible_edges_but_no_complete_bijection"
        end
        push!(failures, Dict{String,Any}(
            "failure_side" => "computed", "state_position" => new_index,
            "state_id" => string(new_id(new_index, new_states[new_index])),
            "strict_signature_candidate_count" => new_signature_count[new_index],
            "eligible_edge_count" => eligible_count, "failure_reason" => reason))
    end

    (; matches, matched_count=length(matches), candidate_edges, failures,
       unmatched_old_indices=unmatched_old, unmatched_new_indices=unmatched_new,
       candidate_edge_count=length(candidate_edges),
       eligible_edge_count=sum(length, candidates_by_old),
       perfect_match=length(old_states) == length(new_states) &&
           length(matches) == length(old_states))
end

n8_cluster_index_labels(clusters) = reduce(vcat,
    (fill(cluster_index, length(cluster)) for (cluster_index, cluster) in enumerate(clusters));
    init=Int[])
