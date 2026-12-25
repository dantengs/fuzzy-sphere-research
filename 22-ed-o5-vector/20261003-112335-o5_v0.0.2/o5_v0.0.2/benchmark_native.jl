# Same physical block, runtime, original Hamiltonian and solver parameters.
# Run alone: timings from concurrent correctness runs are not benchmark results.
include(joinpath(@__DIR__,"run_so3lver.jl"))
using Statistics

out=isempty(ARGS) ? joinpath(@__DIR__,"results","benchmarks") : abspath(ARGS[1])
mkpath(out)
main([joinpath(out,"warmup.toml"),"3","0","0","0","0","4","krylov","1","4","prepared"])
# Warm both action backends and both solver branches on the measured shape.
for backend in ("legacy","prepared"),mode in ("dense","krylov")
    main([joinpath(out,"warm_n6_$(backend)_$(mode).toml"),"6","0","0","0","0","12",mode,"1","16",backend,"64"])
end
receipts=Dict{String,Any}()
for trial in 1:3
    # Alternate order to reduce a fixed order effect; each case rebuilds model,
    # basis and operator. These are warm-process tests, not isolated peak RSS.
    for backend in (isodd(trial) ? ("legacy","prepared") : ("prepared","legacy")),mode in ("dense","krylov")
        GC.gc()
        path=joinpath(out,"n6_$(backend)_$(mode)_trial$(trial).toml")
        main([path,"6","0","0","0","0","12",mode,"1","16",backend,"64"])
        receipts[basename(path)]=TOML.parsefile(path)
    end
end
summary=Dict{String,Any}("status"=>"passed","Norb"=>6,"dimension"=>284,
    "scope"=>"same exact L0,Q1=Q2=0,Nvector even block; not SO5 singlet",
    "measurement"=>"three sequential warm-process trials; cumulative RSS is not route-isolated",
    "num_th"=>1,"blas_threads"=>1,"blocksize"=>16,"krylov_dimension"=>64)
for backend in ("legacy","prepared"),mode in ("dense","krylov")
    rows=[receipts["n6_$(backend)_$(mode)_trial$(t).toml"] for t in 1:3]
    dense=TOML.parsefile(joinpath(out,"n6_legacy_dense_trial1.toml"))["energies"]
    for row in rows
        maximum(abs.(row["energies"][1:12].-dense[1:12]))<1e-8 || error("incomplete/different lowest spectrum")
    end
    summary["$(backend)_$(mode)"]=Dict(
        "total_seconds_median"=>median(r["total_seconds_after_imports"] for r in rows),
        "matvec_seconds_median"=>median(r["matvec_mean_seconds"] for r in rows),
        "solve_seconds_median"=>median(r["stages"]["eigensolve"]["seconds"] for r in rows),
        "solve_allocated_bytes_median"=>median(r["stages"]["eigensolve"]["allocated_bytes"] for r in rows),
        "total_seconds_range"=>collect(extrema(r["total_seconds_after_imports"] for r in rows)),
        "maximum_residual"=>maximum(maximum(r["residuals"]) for r in rows))
end
save_atomic(joinpath(out,"summary.toml"),summary)
