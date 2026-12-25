using SO5DQCP, LinearAlgebra, Random, Statistics
BLAS.set_num_threads(1)
const J=SO5DQCP
function runN(N)
    s=J.build_sector(N); U=J.compact_isometry(s)
    Hs=J.hamiltonian(s,-0.915;compact=true,isometry=U)
    variants=Dict("serial"=>Hs,
      "tpw4"=>J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true),
      "tpw2"=>J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,tiles_per_worker=2),
      "tpw1"=>J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,tiles_per_worker=1))
    x=randn(MersenneTwister(N),size(Hs,1)); x/=norm(x); ref=Hs*x
    times=Dict(k=>Float64[] for k in keys(variants)); y=similar(x)
    for (k,A) in variants; mul!(y,A,x); end
    for r in 1:15, (k,A) in variants; t=@elapsed mul!(y,A,x); push!(times[k],t); end
    println("N=$N threads=",Threads.nthreads())
    for k in ("serial","tpw4","tpw2","tpw1")
        A=variants[k]
        println("  ",k," ntiles=",length(A.full.tiles)," median=",median(times[k])," min=",minimum(times[k])," err=",norm(A*x-ref))
    end
end
runN.(parse.(Int,ARGS))
