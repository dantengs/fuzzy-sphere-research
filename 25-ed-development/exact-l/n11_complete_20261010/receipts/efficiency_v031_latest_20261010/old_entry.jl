using SO5DQCP, FuzzySphereCore, LinearAlgebra, Printf, Dates

function summary_line(io, key, value)
    println(io, "$key = $value")
    println(stdout, "$key = $value")
    flush(stdout)
end

function run_dqcp_sector(N::Int, two_L::Int, q1::Int, q2::Int, u1::Float64, v1::Float64, outdir::String, nev::Int, target_casimir::Float64=0.0)
    mkpath(outdir)
    sumio = open(joinpath(outdir, "summary.toml"), "w")
    summary_line(sumio, "model", "\"SO5DQCP\"")
    summary_line(sumio, "date", "\"$(Dates.now())\"")
    summary_line(sumio, "threads", Threads.nthreads())
    summary_line(sumio, "N", N)
    summary_line(sumio, "two_L", two_L)
    summary_line(sumio, "q1", q1)
    summary_line(sumio, "q2", q2)
    summary_line(sumio, "u1", u1)
    summary_line(sumio, "v1", v1)

    t0 = time()
    println("Building block lazy sector N=$N...")
    s = SO5DQCP.build_block_lazy_sector(N; two_L=two_L, q1=q1, q2=q2)
    GC.gc(true)
    summary_line(sumio, "sector_dim", s.dim)
    summary_line(sumio, "assembly_seconds", round(time() - t0, digits=1))
    summary_line(sumio, "gc_seconds_after_assembly", round(Base.gc_num().total_time / 1e9, digits=1))

    summary_line(sumio, "solver_method", "\"spectral_shift_penalty\"")
    t1 = time()
    println("Solving penalized sector with model-agnostic PenaltyAction...")
    sol = SO5DQCP.solve_penalized_sector(s, u1, v1; target_casimir=target_casimir, mu=3.0, nev=nev, tol=1e-10)

    summary_line(sumio, "ed_seconds", round(time() - t1, digits=1))
    summary_line(sumio, "ed_max_residual", @sprintf("%.3e", maximum(sol.residuals)))
    for (i, e) in enumerate(sol.values)
        summary_line(sumio, "E$(i-1)", @sprintf("%.15e", e))
    end
    summary_line(sumio, "c2_expectation_max_dev", @sprintf("%.3e", maximum(sol.c2_dev)))
    summary_line(sumio, "total_seconds", round(time() - t0, digits=1))
    close(sumio)
    println("DONE DQCP N=$N two_L=$two_L")
end

if abspath(PROGRAM_FILE) == @__FILE__
    N = parse(Int, ARGS[1])
    two_L = parse(Int, ARGS[2])
    q1 = parse(Int, ARGS[3])
    q2 = parse(Int, ARGS[4])
    u1 = parse(Float64, ARGS[5])
    v1 = parse(Float64, ARGS[6])
    outdir = ARGS[7]
    nev = length(ARGS) >= 8 ? parse(Int, ARGS[8]) : 6
    casimir = length(ARGS) >= 9 ? parse(Float64, ARGS[9]) : 0.0
    run_dqcp_sector(N, two_L, q1, q2, u1, v1, outdir, nev, casimir)
end
