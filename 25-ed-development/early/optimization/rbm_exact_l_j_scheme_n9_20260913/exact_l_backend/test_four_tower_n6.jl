using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerDQCP.jl"))
using .FourTowerDQCP

checks = Ref(0)
function check(condition, label)
    condition || error("N=6 gate failed: $label")
    checks[] += 1
end

let
    # Lock the closed-binomial literal generator to the actual FuzzifiED 1.3.0
    # N=4 Terms export before using that independent path at N=6.
    exported = read_fuzzified_terms(normpath(joinpath(
        @__DIR__, "..", "exact_l_oracle", "fuzzified_n4_terms.tsv")))
    generated = literal_fuzzified_terms(4)
    anchor_error = 0.0
    for component in (:Hden, :Hpair)
        exported_dict = Dict(term.ops => term.coefficient for term in exported[component])
        generated_dict = Dict(term.ops => term.coefficient for term in generated[component])
        check(keys(exported_dict) == keys(generated_dict),
              "$component literal-generator key anchor")
        anchor_error = max(anchor_error, maximum(abs(
            exported_dict[key]-generated_dict[key]) for key in keys(exported_dict)))
    end
    check(anchor_error <= 2e-14, "literal-generator coefficient anchor")

    result = validate_n6(samples=2, nev=6)

    check(result.channel_dimension == 556, "exact-L channel dimension")
    check(result.mscheme_dimension == 23096, "q00 M=0 dimension")
    check(result.channel_count == 556, "channel count")
    # The compatibility-key transition enumeration now retains 204 fewer
    # density factors than the pre-join representation.  Task count is not a
    # physics invariant; the independent m-scheme action and spectrum gates
    # below lock the resulting operator.
    check(result.hden_task_count == 87652, "Hden task count")
    check(result.hpair_task_count == 82180, "Hpair task count")
    check(result.transfer_forward_task_count == 38790, "forward-transfer task count")
    check(result.hden_truth_term_count == 876, "literal Hden term count")
    check(result.hpair_truth_term_count == 584, "literal Hpair term count")

    check(result.utree_gram <= 1e-12, "Utree orthonormality")
    check(result.highest_weight_sample_max <= 1e-11, "sampled L-plus nullspace")
    check(result.hden_sample_relative_max <= 1e-11,
          "factorized Hden versus independent m-scheme action")
    check(result.hpair_sample_relative_max <= 1e-11,
          "factorized Hpair versus independent m-scheme action")
    check(result.dense_probe_hden <= 1e-12, "Hden dense versus matrix-free")
    check(result.dense_probe_hpair <= 1e-12, "Hpair dense versus matrix-free")
    check(result.hden_hermiticity <= 1e-12, "Hden Hermiticity")
    check(result.hpair_hermiticity <= 1e-12, "Hpair Hermiticity")

    expected = [
        7.661140392733615,
        8.851069005643364,
        10.63308781587428,
        10.633087815874308,
        12.90529979225934,
        12.905299792259402,
    ]
    check(length(result.low_energies) == 6, "low-energy count")
    check(maximum(abs.(result.low_energies-expected)) <= 1e-10,
          "low-energy regression")
    check(maximum(result.low_residuals) <= 1e-11, "low-energy residuals")
    check(issorted(result.low_energies), "low-energy ordering")
    check(all(isfinite, result.low_energies), "finite low energies")

    println("JULIA_VERSION=", VERSION)
    println("n4_literal_generator_anchor=", anchor_error)
    println("N6_METRICS")
    for name in (
        :channel_dimension, :mscheme_dimension, :channel_count,
        :hden_task_count, :hpair_task_count, :transfer_forward_task_count,
        :hden_truth_term_count, :hpair_truth_term_count,
        :build_seconds, :utree_seconds, :truth_compare_seconds,
        :matvec_hden_seconds, :matvec_hpair_seconds,
        :reduced_dense_seconds, :decomposition_seconds,
        :utree_gram, :highest_weight_sample_max,
        :hden_sample_relative_max, :hpair_sample_relative_max,
        :dense_probe_hden, :dense_probe_hpair,
        :hden_hermiticity, :hpair_hermiticity,
        :low_energies, :low_residuals,
    )
        println(name, "=", getproperty(result, name))
    end
    println("N6_TESTS_PASSED=", checks[])
end
