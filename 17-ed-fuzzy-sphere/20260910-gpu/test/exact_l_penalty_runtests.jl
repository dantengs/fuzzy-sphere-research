using LinearAlgebra

include(joinpath(@__DIR__, "..", "scripts", "ExactLProjectionPilot.jl"))
using .ExactLProjectionPilot
include(joinpath(@__DIR__, "..", "scripts", "ExactLPenaltyPilot.jl"))
using .ExactLPenaltyPilot

check(condition, message) = condition || error("exact-L penalty check failed: $message")

dense = compute_o5_exact_l_pilot(; N=4, sector="00p", ell=0, nev=8)
penalty = compute_o5_exact_l_penalty(; N=4, sector="00p", ell=0, nev=8,
    backend=:cpu, penalty=1.0, solve_states=16, ncv=40)
report = penalty.report
energies = [record["energy"] for record in penalty.published]
check(maximum(abs.(energies - dense.target_values[1:8])) <= 1e-10,
    "penalty and dense exact-L spectra")
check(report["target_capture_certified"] === true, "target capture certification")
check(report["max_published_h_residual"] <= 1e-10, "H residual")
check(report["max_published_l2_residual"] <= 1e-10, "L2 residual")
check(report["native_exact_l_basis"] === false, "native-basis claim guard")
check(report["reduced_gpu_operator"] === false, "GPU-memory claim guard")

unsafe_rejected = let
    try
        compute_o5_exact_l_penalty(; N=7, sector="00p", ell=0, nev=8,
            backend=:cuda, solve_states=12, ncv=72)
        false
    catch exception
        occursin("missed a low-energy multiplicity", sprint(showerror, exception))
    end
end
check(unsafe_rejected, "unsafe N>=7 undersolve guard")
println("PASS sparse exact-L penalty oracle against N=4 dense projection")
