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
    prep = O5Vector.prepare_exact_l(N; L, M=0, q1, q2=0, parity, context=ctx)
    GC.gc(true)
    summary_line(sumio, "sector_dim", length(prep.space))
    summary_line(sumio, "assembly_seconds", round(time() - t0, digits=1))
    summary_line(sumio, "gc_seconds_after_assembly", round(Base.gc_num().total_time / 1e9, digits=1))

    t1 = time()
    it = O5Vector.flavour_hw_isometry_iter(prep.space; casimir, C2=prep.observables.C2, tol=1e-13)
    W = it.W
    summary_line(sumio, "hw_dim", it.dim)
    summary_line(sumio, "hw_probe_estimate", it.probe)
    summary_line(sumio, "filter_degree", it.degree)
    summary_line(sumio, "filter_lamax", round(it.lamax, digits=3))
    summary_line(sumio, "filter_seconds", round(time() - t1, digits=1))
    summary_line(sumio, "filter_residual", @sprintf("%.3e", it.residual))

    # Subspace ED: parent is the parallel CSR action of the combined H.
    t2 = time()
    coeff = prep.family.coefficients(THETA)
    H = sum(a .* t for (a, t) in zip(coeff, prep.family.terms))
    action = FuzzySphereCore.RowSparseAction(H)
    S = O5Vector.SubspaceAction(action, W)
    sol = lowest_states(S; nev, tol=1e-10)
    summary_line(sumio, "ed_seconds", round(time() - t2, digits=1))
    summary_line(sumio, "ed_iterations", sol.info[:iterations])
    summary_line(sumio, "ed_max_residual", @sprintf("%.3e", maximum(sol.residuals)))
    for (i, e) in enumerate(sol.E)
        summary_line(sumio, "E$(i-1)", @sprintf("%.15e", e))
    end

    # C2 expectation on eigenstates must sit at the target Casimir.
    Vf = W * sol.V
    c2v = diag(Vf' * (prep.observables.C2 * Vf))
    summary_line(sumio, "c2_expectation_max_dev", @sprintf("%.3e", maximum(abs.(c2v .- casimir))))

    if mode == "check"
        t3 = time()
        de = O5Vector.flavour_hw_isometry(prep.space; casimir, C2=prep.observables.C2)
        sv = svdvals(de.W' * W)
        summary_line(sumio, "dense_dim", size(de.W, 2))
        summary_line(sumio, "dense_seconds", round(time() - t3, digits=1))
        summary_line(sumio, "subspace_err_vs_dense", @sprintf("%.3e", 1 - minimum(sv)))
    else
        serialize(joinpath(outdir, "isometry.jls"), W)
        serialize(joinpath(outdir, "eigenpairs.jls"), (E=sol.E, V=sol.V))
    end
    summary_line(sumio, "total_seconds", round(time() - t0, digits=1))
    close(sumio)
    println("DONE $mode N=$N L=$L q1=$q1 hw=$(it.dim)")
end

mode = ARGS[1]
N = parse(Int, ARGS[2]); L = parse(Int, ARGS[3])
q1 = parse(Int, ARGS[4]); parity = parse(Int, ARGS[5])
casimir = parse(Float64, ARGS[6]); outdir = ARGS[7]
nev = length(ARGS) >= 8 ? parse(Int, ARGS[8]) : 12
mode in ("run", "check") || error("mode must be run or check")
run_sector(mode, N, L, q1, parity, casimir, outdir, nev)
