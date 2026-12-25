# Solve an existing reduced payload; no basis construction or Casimir action.
using LinearAlgebra, Serialization, TOML, Random, SHA
const ROOT = normpath(joinpath(@__DIR__, "../.."))
pushfirst!(LOAD_PATH, joinpath(ROOT, "packages"))
using FuzzySphereCore
include("action.jl")
using .ExactLReducedAction
include("arpack_adapter.jl")
using .ReducedArpackSolver

function main(payload_path, output, baseline_path)
    started = time()
    BLAS.set_num_threads(parse(Int, get(ENV, "PROBE_BLAS_THREADS", "4")))
    load_seconds = @elapsed payload = deserialize(payload_path)
    reference = TOML.parsefile(baseline_path)
    g = reference["coupling"]
    action_mode = get(ENV, "SOLVER_ACTION_MODE", "merged")
    action_mode in ("merged","components") || error("Unknown action mode")
    assembly_seconds = @elapsed A = action_mode == "merged" ? dense_matrix(ReducedAction(payload.Hd, payload.Hp, g)) : ReducedAction(payload.Hd, payload.Hp, g)
    size(A, 1) == reference["rank"] || error("Saved irrep dimension mismatch")
    solve_seconds = @elapsed states = lowest_arpack(A; nev=8,
        tol=1e-9, atol=2e-8, maxiter=1200, ncv=160)
    residuals = [norm(A * states.V[:,i] - states.E[i] * states.V[:,i]) for i in 1:8]
    error_E = maximum(abs.(states.E[1:6] - reference["target_energies"]))
    maximum(residuals) <= 2e-8 || error("Reduced-space H residual failed")
    error_E <= 2e-8 || error("Saved baseline energy comparison failed")
    x = randn(MersenneTwister(9), size(A,1)); y = similar(x)
    mul!(y,A,x)
    warm = (@elapsed for _ in 1:200; mul!(y,A,x); end) / 200
    report = Dict("status"=>"PASS_SAVED_PROJECTION_LOW_ENERGIES",
        "scope"=>"Reuse existing projection and Hd/Hp; no new basis or Casimir calculation; residuals checked in reduced space",
        "payload"=>abspath(payload_path), "payload_sha256"=>bytes2hex(open(sha256,payload_path)),
        "baseline"=>abspath(baseline_path), "target"=>reference["target"], "dimension"=>size(A,1), "coupling"=>g,
        "solver"=>"arpack", "action_mode"=>action_mode, "assembly_seconds"=>assembly_seconds,
        "load_seconds"=>load_seconds, "solve_seconds"=>solve_seconds,
        "warm_Hv_seconds"=>warm, "total_in_main_seconds"=>time()-started,
        "target_energies"=>states.E[1:6], "guard_energies"=>states.E[7:8],
        "absolute_residuals"=>residuals, "baseline_max_energy_error"=>error_E,
        "iterations"=>states.info.iterations, "matvecs"=>states.info.matvecs,
        "julia_threads"=>Threads.nthreads(), "blas_threads"=>BLAS.get_num_threads())
    mkpath(output)
    open(joinpath(output,"report.toml"),"w") do io; TOML.print(io,report); end
    serialize(joinpath(output,"states.jls"),(E=states.E,V=states.V))
    println("PASS dimension=",size(A,1)," energy_error=",error_E," residual=",maximum(residuals))
    println("load_seconds=",load_seconds," solve_seconds=",solve_seconds," warm_Hv_seconds=",warm)
end
length(ARGS)==3 || error("Usage: solve_saved.jl reduced.jls output_directory baseline.toml")
main(ARGS...)
