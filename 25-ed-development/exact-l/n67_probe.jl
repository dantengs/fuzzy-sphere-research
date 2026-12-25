using SO5DQCP, LinearAlgebra, Random, Statistics
BLAS.set_num_threads(1)
const J=SO5DQCP
function runN(N)
    s=J.build_sector(N); U=J.compact_isometry(s)
    Hs=J.hamiltonian(s,-0.915;compact=true,isometry=U)
    variants=Dict(
      "serial"=>Hs,
      "par_default"=>J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true),
      "par_gath1"=>J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,layout_parallel_dim=1),
      "par_orb1"=>J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,orbit_parallel_work=1),
      "par_gates1"=>J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,layout_parallel_dim=1,orbit_parallel_work=1))
    x=randn(MersenneTwister(N),size(Hs,1)); x/=norm(x); ref=Hs*x
    times=Dict(k=>Float64[] for k in keys(variants)); y=similar(x)
    for (k,A) in variants; mul!(y,A,x); end
    for r in 1:31, (k,A) in variants; t=@elapsed mul!(y,A,x); push!(times[k],t); end
    println("N=$N threads=",Threads.nthreads()," dim=",s.dim," orbitwork=",sum(length(o.q)+size(o.q,1) for o in U.orbits;init=0))
    for k in ("serial","par_default","par_gath1","par_orb1","par_gates1")
        println("  ",k," median=",median(times[k])," min=",minimum(times[k])," err=",norm(variants[k]*x-ref))
    end
end
runN.(parse.(Int,ARGS))
