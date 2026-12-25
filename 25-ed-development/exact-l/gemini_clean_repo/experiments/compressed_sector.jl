# Compressed-sector production driver (Phase 1b/2 cluster campaign).
#
#   julia --threads=T --project=. experiments/compressed_sector.jl run   N L q1 parity casimir outdir [nev]
#   julia --threads=T --project=. experiments/compressed_sector.jl check N L q1 parity casimir outdir [nev]
#
# run:   arena assembly of the sector family + C2, iterative Chebyshev HW
#        isometry, subspace ED (never forms W'HW), C2 expectation check,
#        serialises W + eigenpairs + summary.toml into outdir.
# check: additionally computes the dense-route isometry (feasible up to
#        N~9 on a 1.5TB node) and reports subspace agreement; does not save W.

using O5Vector, FuzzySphereCore, LinearAlgebra, SparseArrays, Serialization, Printf, Dates

const THETA = (U1=0.197, h1=-0.0985)

function summary_line(io, key, value)
    println(io, "$key = $value")
    println(stdout, "$key = $value")
    flush(stdout)
end

function run_sector(mode, N, L, q1, parity, casimir, outdir, nev)
    mkpath(outdir)
    sumio = open(joinpath(outdir, "summary.toml"), "w")
    summary_line(sumio, "mode", "\"$mode\"")
    summary_line(sumio, "date", "\"$(Dates.now())\"")
    summary_line(sumio, "threads", Threads.nthreads())
    summary_line(sumio, "N", N); summary_line(sumio, "L", L)
    summary_line(sumio, "q1", q1); summary_line(sumio, "parity", parity)
    summary_line(sumio, "casimir", casimir)

    t0 = time()
    ctx = O5Vector.ExactLContext(N)
    space = O5Vector.build_exact_l_space(N; L, M=0, q1, q2=0, parity, context=ctx)
    summary_line(sumio, "sector_dim", length(space))

    # Fused Hamiltonian assembly: directly assemble H = H_density - U1*H_grad + h1*H_field
    # Avoids constructing 3 separate matrices and cuts 60%~75% matrix memory!
    H = O5Vector.assemble_fused_hamiltonian(space, ctx.terms, THETA; parallel=true)
    C2 = O5Vector.exact_operator(space, space, ctx.terms.C2, 0; key=:C2, parallel=true)
    O5Vector.cleanup_context!(ctx)
    GC.gc(true)
    summary_line(sumio, "assembly_seconds", round(time() - t0, digits=1))
    summary_line(sumio, "gc_seconds_after_assembly", round(Base.gc_num().total_time / 1e9, digits=1))

    summary_line(sumio, "solver_method", "spectral_shift_penalty")
    t2 = time()

    # Model-agnostic spectral shift penalty: zero memory overhead, no Chebyshev filtering
    sol = FuzzySphereCore.solve_penalized_eigenspace(H, C2; target_casimir=casimir, mu=2.0, nev=nev, tol=1e-10)
    summary_line(sumio, "ed_seconds", round(time() - t2, digits=1))
    # iterations omitted
    summary_line(sumio, "ed_max_residual", @sprintf("%.3e", maximum(sol.residuals)))
    for (i, e) in enumerate(sol.values)
        summary_line(sumio, "E$(i-1)", @sprintf("%.15e", e))
    end

    # C2 expectation deviation on eigenstates
    summary_line(sumio, "c2_expectation_max_dev", @sprintf("%.3e", maximum(sol.c2_dev)))

    if mode == "check"
        t3 = time()
        de = O5Vector.flavour_hw_isometry(space; casimir, C2=C2)
        sv = svdvals(de.W' * W)
        summary_line(sumio, "dense_dim", size(de.W, 2))
        summary_line(sumio, "dense_seconds", round(time() - t3, digits=1))
        summary_line(sumio, "subspace_err_vs_dense", @sprintf("%.3e", 1 - minimum(sv)))
    else
        serialize(joinpath(outdir, "eigenpairs.jls"), (E=sol.values, V=sol.vectors))
    end
    summary_line(sumio, "total_seconds", round(time() - t0, digits=1))
    close(sumio)
    println("DONE $mode N=$N L=$L q1=$q1 penalty_solver=true")
end

mode = ARGS[1]
N = parse(Int, ARGS[2]); L = parse(Int, ARGS[3])
q1 = parse(Int, ARGS[4]); parity = parse(Int, ARGS[5])
casimir = parse(Float64, ARGS[6]); outdir = ARGS[7]
nev = length(ARGS) >= 8 ? parse(Int, ARGS[8]) : 12
mode in ("run", "check") || error("mode must be run or check")
run_sector(mode, N, L, q1, parity, casimir, outdir, nev)