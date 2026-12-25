
repo, outdir = ARGS[1], ARGS[2]
mkpath(outdir)
include(joinpath(repo,"scripts","load.jl"))
using SO5DQCP, LinearAlgebra, Random

io = open(joinpath(outdir,"dqcp.txt"),"w")
for N in (6,7)
    s=build_sector(N); U=compact_isometry(s)
    ser=hamiltonian(s,-0.915;compact=true,isometry=U,parallel=false)
    par=hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true)
    rng=MersenneTwister(100+N); x=randn(rng,size(ser,1))
    ys=ser*x
    yp=par*x
    println(io,"N=$N fulldim=$(size(ser.full,1)) compactdim=$(size(ser,1)) par_vs_ser_maxdiff=$(maximum(abs,yp-ys))")
    for r in 1:3
        mul!(yp,par,x)
        println(io,"N=$N repeat$r maxdiff=$(maximum(abs,yp-ys))")
    end
    write(joinpath(outdir,"y_ser_N$N.bin"), ys)
    write(joinpath(outdir,"y_par_N$N.bin"), yp)
    if N>=7 && hasfield(typeof(par),:full) && isdefined(SO5DQCP,:DEFAULT_LAYOUT_PARALLEL_DIM)
        old=hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,
                        tiles_per_worker=4,layout_parallel_dim=32768,orbit_parallel_work=32768)
        yo=old*x
        println(io,"N=$N oldknobs_vs_newdefault_maxdiff=$(maximum(abs,yo-yp))")
        write(joinpath(outdir,"y_oldknobs_N$N.bin"), yo)
    end
    flush(io)
end
close(io)
println("DQCPDONE")
