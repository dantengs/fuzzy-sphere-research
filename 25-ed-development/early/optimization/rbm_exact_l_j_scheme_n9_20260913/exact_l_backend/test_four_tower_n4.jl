using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerDQCP.jl"))
using .FourTowerDQCP

const TERMS_PATH = normpath(joinpath(
    @__DIR__, "..", "exact_l_oracle", "fuzzified_n4_terms.tsv"))

checks = Ref(0)
function check(condition, label)
    condition || error("N=4 gate failed: $label")
    checks[] += 1
end

let
    result = validate_n4(TERMS_PATH)

    check(result.channel_dimension == 26, "exact-L channel dimension")
    check(result.utree_shape == (286, 26), "signed Utree shape")
    check(result.utree_gram <= 1e-12, "Utree orthonormality")
    check(result.utree_highest_weight <= 1e-12, "highest-weight residual")

    check(result.pandya_residual <= 1e-12, "Pandya reconstruction")
    check(result.transfer_blocks_checked == 64, "directional blocks checked")
    check(result.transfer_relative <= 1e-11, "directional transfer matrix")
    check(result.transfer_max_block_relative <= 1e-11, "directional transfer blocks")

    check(result.hden_relative <= 1e-11, "Hden versus literal truth")
    check(result.hpair_relative <= 1e-11, "Hpair versus literal truth")
    check(result.hden_hermiticity <= 1e-12, "Hden Hermiticity")
    check(result.hpair_hermiticity <= 1e-12, "Hpair Hermiticity")

    check(result.spectrum_hden <= 1e-11, "Hden spectrum")
    check(result.spectrum_hpair <= 1e-11, "Hpair spectrum")
    check(result.spectrum_combo <= 1e-11, "Hden - 0.915 Hpair spectrum")
    check(result.matvec_hden <= 1e-12, "Hden matrix-free action")
    check(result.matvec_hpair <= 1e-12, "Hpair matrix-free action")

    # The TSV is a fixed, direct FuzzifiED 1.3.0 Terms export.  Reading it here
    # makes term count and the number-conserving quartic operator grading part
    # of the executable interface, not documentary metadata.
    truth_terms = read_fuzzified_terms(TERMS_PATH)
    check(length(truth_terms[:Hden]) == 264, "Hden truth term count")
    check(length(truth_terms[:Hpair]) == 176, "Hpair truth term count")
    check(all(term -> count(first, term.ops) == 2, truth_terms[:Hden]),
          "Hden number conservation")
    check(all(term -> count(first, term.ops) == 2, truth_terms[:Hpair]),
          "Hpair number conservation")

    println("N4_METRICS")
    for name in (
        :channel_dimension, :utree_shape, :utree_gram,
        :utree_highest_weight, :pandya_residual,
        :transfer_relative, :transfer_max_block_relative,
        :transfer_blocks_checked, :hden_relative, :hpair_relative,
        :hden_hermiticity, :hpair_hermiticity,
        :spectrum_hden, :spectrum_hpair, :spectrum_combo,
        :matvec_hden, :matvec_hpair,
    )
        println(name, "=", getproperty(result, name))
    end
    println("N4_TESTS_PASSED=", checks[])
end
