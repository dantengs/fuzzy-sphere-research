# One route per fresh Julia process. Startup/imports excluded from time, included
# in the OS high-water memory counter. Compare files with identical n and mode.
include(joinpath(@__DIR__,"run_so3lver.jl"))
length(ARGS)>=3 || error("usage: benchmark_isolated.jl output.toml n backend [mode=krylov]")
output,n,backend=ARGS[1:3]
mode=length(ARGS)>=4 ? ARGS[4] : "krylov"
main([output*".warmup.toml","3","0","0","0","0","4","krylov","1","4",backend])
GC.gc()
main([output,n,"0","0","0","0","12",mode,"1","16",backend,"64"])
