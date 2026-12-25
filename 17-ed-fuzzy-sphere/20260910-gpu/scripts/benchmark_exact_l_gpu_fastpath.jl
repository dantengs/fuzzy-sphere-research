#!/usr/bin/env julia

include(joinpath(@__DIR__, "ExactLPenaltyPilot.jl"))
using .ExactLPenaltyPilot
using CUDA
using FuzzifiED
using KrylovKit
using LinearAlgebra
using Printf
using SparseArrays

const Common = ExactLPenaltyPilot.O5Phase1Common

seconds_since(t0) = (time_ns() - t0) / 1e9

function main(args=ARGS)
    length(args) in (4, 5) || error(
        "usage: benchmark_exact_l_gpu_fastpath.jl N solve_states ncv eager [arnoldi|lanczos]")
    N = parse(Int, args[1])
    solve_states = parse(Int, args[2])
    ncv = parse(Int, args[3])
    eager = parse(Bool, lowercase(args[4]))
    solver = length(args) == 5 ? Symbol(lowercase(args[5])) : :lanczos
    solver in (:arnoldi, :lanczos) || error("solver must be arnoldi or lanczos")
    solve_states >= 9 || error("need at least eight states plus a boundary state")
    ncv >= solve_states + 2 || error("ncv must exceed solve_states")
    CUDA.functional() || error("CUDA is unavailable")
    CUDA.allowscalar(false)

    spec = only(filter(s -> s.tag == "00p", Common.COARSE_SECTORS))
    total0 = time_ns()

    build0 = time_ns()
    model = Common.build_o5_sector(N, spec; observables=false)
    l2mat = OpMat(Operator(model.basis, model.l2terms); disp_std=false)
    H = SparseMatrixCSC(model.hmat)
    L2 = SparseMatrixCSC(l2mat)
    penalty = H + L2
    dropzeros!(penalty)
    build_seconds = seconds_since(build0)

    transfer0 = time_ns()
    penalty_gpu = CUDA.CUSPARSE.CuSparseMatrixCSC(penalty)
    initial_gpu = CuArray(Common.explicit_initvec(size(penalty, 1)))
    CUDA.synchronize()
    transfer_seconds = seconds_since(transfer0)

    algorithm_type = solver === :arnoldi ? KrylovKit.Arnoldi : KrylovKit.Lanczos
    algorithm = algorithm_type(krylovdim=ncv, maxiter=100, tol=1e-8,
        orth=KrylovKit.ModifiedGramSchmidt2(), eager=eager, verbosity=0)
    solve0 = time_ns()
    values, vectors, info = KrylovKit.eigsolve(
        x -> penalty_gpu * x,
        initial_gpu,
        solve_states,
        :SR,
        algorithm,
    )
    CUDA.synchronize()
    solve_seconds = seconds_since(solve0)

    d2h0 = time_ns()
    host_values = Float64.(real.(values))
    host_vectors = hcat(Array.(vectors)...)
    d2h_seconds = seconds_since(d2h0)
    @printf("raw solver=%s build=%.6f transfer=%.6f solve=%.6f d2h=%.6f converged=%d numiter=%d numops=%d\n",
        string(solver), build_seconds, transfer_seconds, solve_seconds,
        d2h_seconds, Int(info.converged), Int(info.numiter), Int(info.numops))

    post0 = time_ns()
    order = sortperm(host_values)
    polished_values, polished_vectors, _ =
        ExactLPenaltyPilot._rayleigh_ritz_subspace(
            penalty, host_values[order], host_vectors[:, order])
    polished_values, polished_vectors, prefix =
        ExactLPenaltyPilot._certified_low_energy_prefix(
            penalty, polished_values, polished_vectors;
            minimum_states=9,
            tolerance=ExactLPenaltyPilot.RETURNED_RESIDUAL_TOL,
        )
    records = ExactLPenaltyPilot._state_records(
        H, L2, polished_values, polished_vectors, 1.0)
    target = sort!(filter(record -> record["ell"] == 0, records);
        by=record -> record["energy"])
    length(target) >= 9 || error("fewer than nine certified L=0 states")
    maximum(record["relative_h_residual"] for record in target[1:8]) <= 1e-8 ||
        error("published H residual failed")
    maximum(record["relative_l2_residual"] for record in target[1:8]) <= 1e-8 ||
        error("published L2 residual failed")
    post_seconds = seconds_since(post0)

    @printf("N=%d dim=%d nnz=%d solve_states=%d ncv=%d eager=%s solver=%s\n",
        N, size(penalty, 1), nnz(penalty), solve_states, ncv, string(eager),
        string(solver))
    @printf("build=%.6f transfer=%.6f solve=%.6f d2h=%.6f post=%.6f total=%.6f\n",
        build_seconds, transfer_seconds, solve_seconds, d2h_seconds,
        post_seconds, seconds_since(total0))
    @printf("converged=%d numiter=%d numops=%d certified_prefix=%d max_prefix_residual=%.3e\n",
        Int(info.converged), Int(info.numiter), Int(info.numops),
        prefix["certified_prefix_states"],
        prefix["maximum_certified_prefix_residual"])
    @printf("max_H=%.3e max_L2=%.3e cutoff_gap=%.3e\n",
        maximum(record["relative_h_residual"] for record in target[1:8]),
        maximum(record["relative_l2_residual"] for record in target[1:8]),
        target[9]["energy"] - target[8]["energy"])
    println("energies=" * join((@sprintf("%.17g", record["energy"])
        for record in target[1:8]), ","))
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
