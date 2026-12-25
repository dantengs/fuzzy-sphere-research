#!/usr/bin/env julia

# The block-cache generator stores eigensolver output in state_index/operator
# identity order.  It does not promise global energy order.  This diagnostic
# records departures from energy order without changing that storage identity.

const DQCP_KK_RECOVERY_BATCH_ID_20260905_V3 =
    "clusterseu_20260905_dqcp_kk_n10_wave3_recovery_v3"
const DQCP_KK_RECOVERY_ROOT_20260905_V3 =
    "clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3"

function cache_energy_order_diagnostic_20260905_v3(levels; model_id, nm,
        cache_kind, sector_index)
    isempty(levels) && error("empty cached level collection")
    indices = Int[level.state_index for level in levels]
    indices == collect(1:length(levels)) ||
        error("full cache storage order must equal state_index 1:n")
    energies = Float64[level.energy for level in levels]
    all(isfinite, energies) || error("nonfinite full cache energy")

    inversions = Int[]
    drops = Float64[]
    for i in 1:(length(energies) - 1)
        drop = energies[i] - energies[i + 1]
        if drop > 0
            push!(inversions, i)
            push!(drops, drop)
        end
    end
    energy_permutation = sortperm(eachindex(energies);
        by=i -> (energies[i], indices[i]), alg=Base.Sort.MergeSort)
    energy_rank = zeros(Int, length(levels))
    for (rank, storage_position) in enumerate(energy_permutation)
        energy_rank[storage_position] = rank
    end
    max_rank_displacement = maximum(abs(energy_rank[i] - i) for i in eachindex(energy_rank))

    if isempty(inversions)
        worst_left = 0
        worst_right = 0
        worst_left_energy = 0.0
        worst_right_energy = 0.0
        max_drop = 0.0
    else
        worst_at = argmax(drops)
        worst_left = indices[inversions[worst_at]]
        worst_right = indices[inversions[worst_at] + 1]
        worst_left_energy = energies[inversions[worst_at]]
        worst_right_energy = energies[inversions[worst_at] + 1]
        max_drop = drops[worst_at]
    end
    return (
        model_id=String(model_id), nm=Int(nm), cache_kind=String(cache_kind),
        sector_index=Int(sector_index), state_count=length(levels),
        storage_index_contiguous=true,
        adjacent_inversion_count=length(inversions),
        max_adjacent_inversion=max_drop,
        max_rank_displacement=max_rank_displacement,
        worst_left_state_index=worst_left,
        worst_right_state_index=worst_right,
        worst_left_energy=worst_left_energy,
        worst_right_energy=worst_right_energy,
        minimum_energy=minimum(energies), maximum_energy=maximum(energies),
        ordering_contract="state_index_identity_preserved_energy_sorted_only_at_use_sites",
    )
end
