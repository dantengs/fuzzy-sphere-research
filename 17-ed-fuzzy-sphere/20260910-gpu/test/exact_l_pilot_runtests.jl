using LinearAlgebra

include(joinpath(@__DIR__, "..", "scripts", "ExactLProjectionPilot.jl"))
using .ExactLProjectionPilot

check(condition, message) = condition || error("exact-L pilot check failed: $message")

function algebra_oracle()
    H = Matrix(Diagonal([1.0, 2.0, 3.0, 4.0]))
    L2 = Matrix(Diagonal([0.0, 0.0, 2.0, 6.0]))
    result = decompose_exact_l(H, L2, 0)
    check(result.report["full_mscheme_dimension"] == 4, "synthetic full dimension")
    check(result.report["target_exact_l_dimension"] == 2, "synthetic L=0 dimension")
    check(result.target_values == [1.0, 2.0], "synthetic target spectrum")
    check(result.report["full_spectrum_relative_error"] == 0.0, "synthetic full spectrum")
    check(result.report["commutator_relative_defect"] == 0.0, "synthetic commutator")
    println("PASS exact-L algebra oracle")
end

function physical_oracle()
    result = compute_o5_exact_l_pilot(; N=4, sector="00p", ell=0, nev=8)
    report = result.report
    check(report["model"] == "O(5) fuzzy-sphere", "physical model identity")
    check(report["full_mscheme_dimension"] == 78, "physical m-scheme dimension")
    check(report["target_exact_l_dimension"] == 20, "physical L=0 dimension")
    check(report["vector_dimension_reduction_factor"] == 3.9, "physical reduction factor")
    check(result.published == 8, "published state count")
    check(issorted(result.target_values), "target spectrum ordering")
    check(report["full_spectrum_relative_error"] <= 1e-10, "full-spectrum reconstruction")
    check(report["commutator_relative_defect"] <= 1e-10, "H/L2 commutator")
    check(report["max_target_h_residual"] <= 1e-10, "target H residual")
    check(report["max_target_l2_residual"] <= 1e-10, "target L2 residual")
    check(sum(block["dimension"] for block in report["blocks"]) == 78, "block completeness")
    check(report["native_exact_l_basis"] === false, "native-basis claim guard")
    check(report["gpu_backend"] === false, "GPU claim guard")
    println("PASS real O(5) N=4 exact-L physical pilot")
end

function dimension_census_oracle()
    n4 = exact_l_dimension_census(; N=4, sector="00p", ell=0)
    n6 = exact_l_dimension_census(; N=6, sector="00p", ell=0)
    n7 = exact_l_dimension_census(; N=7, sector="00p", ell=0)
    check(n4["target_exact_l_dimension"] == 20, "N=4 census")
    check(n6["full_mscheme_dimension"] == 4450, "N=6 m-scheme census")
    check(n6["target_exact_l_dimension"] == 284, "N=6 exact-L census")
    check(n6["dense_projection_oracle_feasible"] === true, "N=6 dense feasibility")
    check(n7["full_mscheme_dimension"] == 39751, "N=7 m-scheme census")
    check(n7["target_exact_l_dimension"] == 1456, "N=7 exact-L census")
    check(n7["dense_projection_oracle_feasible"] === false, "N=7 dense guard")
    println("PASS exact-L N=4/6/7 dimension census")
end

algebra_oracle()
physical_oracle()
dimension_census_oracle()
