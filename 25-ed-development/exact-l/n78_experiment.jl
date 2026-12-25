using SO5DQCP, LinearAlgebra, Random, Statistics
BLAS.set_num_threads(1)
const J=SO5DQCP
function runN(N)
    t0=time(); s=J.build_sector(N); U=J.compact_isometry(s)
    println("N=$N build+iso=",time()-t0," dim=",s.dim," compact=",U.compact_dimension,
            " orbitwork=",sum(length(o.q)+size(o.q,1) for o in U.orbits;init=0))
    Hs=J.hamiltonian(s,-0.915;compact=true,isometry=U)
    Pdef=J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true)
    Plow=J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,layout_parallel_dim=1,orbit_parallel_work=1)
    x=randn(MersenneTwister(N),size(Hs,1)); x/=norm(x)
    ref=Hs*x
    variants=Dict("serial"=>Hs,"par_default"=>Pdef,"par_gates1"=>Plow)
    times=Dict(k=>Float64[] for k in keys(variants))
    y=similar(x)
    for (k,A) in variants; mul!(y,A,x); end
    for r in 1:15, (k,A) in variants
        t=@elapsed mul!(y,A,x); push!(times[k],t)
    end
    for k in keys(variants)
        println("N=$N ",k," median=",median(times[k])," min=",minimum(times[k]),
                " err=",norm(variants[k]*x-ref))
    end
end
runN.(parse.(Int,ARGS))
