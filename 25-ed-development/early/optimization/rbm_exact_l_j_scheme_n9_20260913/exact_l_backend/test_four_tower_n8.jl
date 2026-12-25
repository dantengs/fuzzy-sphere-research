using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerDQCP.jl"))
using .FourTowerDQCP

checks = Ref(0)
function check(condition, label)
    condition || error("N=8 gate failed: $label")
    checks[] += 1
end

let
    result = validate_n8(nev=4, krylov_dim=160, sample_pairs=2)

    check(result.channel_dimension == 26452, "exact-L channel dimension")
    check(result.channel_count == 17352, "FourChannel count")
    check(result.multiplicity_channel_count == 3332, "multiplicity-channel count")
    check(result.maximum_channel_size == 16, "maximum channel block")
    check(result.tower_multiplicity_sectors == [(4,4,2),(4,8,2)],
          "one-tower alpha multiplicities")

    check(result.hden_task_count == 29877600, "Hden factor-task census")
    check(result.hpair_task_count == 43152768, "Hpair factor-task census")
    check(result.transfer_forward_task_count == 21178588,
          "directional-transfer factor-task census")
    check(result.hden_nnz == 18996850, "packed Hden nnz")
    check(result.hpair_base_nnz == 1589972, "packed Hpair-base nnz")
    check(result.transfer_forward_nnz == 67664034, "packed transfer nnz")
    check(result.packed_bytes < 1_200_000_000, "packed memory bound")

    check(result.finite_action, "finite matrix-free action")
    check(result.hden_hermiticity <= 1e-12, "matrix-free Hden Hermiticity")
    check(result.hpair_hermiticity <= 1e-12, "matrix-free Hpair Hermiticity")
    check(result.density_blocks_checked == 2, "multiplicity density blocks")
    check(result.transfer_blocks_checked == 2, "multiplicity transfer blocks")
    check(result.density_block_relative_max <= 1e-11,
          "multiplicity density blocks versus literal m-scheme")
    check(result.transfer_block_relative_max <= 1e-11,
          "directional transfer blocks versus literal m-scheme")
    check(result.selected_tree_norm_max <= 1e-11, "selected tree normalization")

    expected = [
        10.872350335193055,
        11.904361151320778,
        13.445224148872832,
        13.445224148872926,
    ]
    check(length(result.low_energies) == 4, "low-energy count")
    check(maximum(abs.(result.low_energies-expected)) <= 1e-9,
          "low-energy regression")
    check(maximum(result.low_residuals) <= 1e-11, "normalized Ritz residuals")
    check(result.ritz_norm_max <= 1e-12, "Ritz normalization")
    check(result.lanczos_iterations == 160, "Lanczos dimension")

    println("JULIA_VERSION=", VERSION)
    println("N8_METRICS")
    for name in (
        :channel_dimension, :channel_count, :multiplicity_channel_count,
        :maximum_channel_size, :tower_multiplicity_sectors,
        :hden_task_count, :hpair_task_count, :transfer_forward_task_count,
        :hden_nnz, :hpair_base_nnz, :transfer_forward_nnz, :packed_bytes,
        :build_seconds, :matvec_seconds, :block_truth_seconds,
        :eigensolve_seconds, :hden_hermiticity, :hpair_hermiticity,
        :finite_action, :density_block_relative_max,
        :transfer_block_relative_max, :density_blocks_checked,
        :transfer_blocks_checked, :selected_tree_norm_max,
        :low_energies, :low_residuals, :ritz_norm_max, :lanczos_iterations,
    )
        println(name, "=", getproperty(result, name))
    end
    println("N8_TESTS_PASSED=", checks[])
end
