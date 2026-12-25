using SO5DQCP, LinearAlgebra, Random, Statistics
BLAS.set_num_threads(1)
const J=SO5DQCP
t0=time(); s=J.build_sector(9); U=J.compact_isometry(s); println("build+iso seconds=",time()-t0)
Hs=J.hamiltonian(s,-0.915;compact=true,isometry=U)
variants=Dict("default(tpw4)"=>J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true))
for tpw in (1,2,3)
    variants["tpw$tpw"]=J.CompactAction(J.BlockAction(s,1.0,-0.915;parallel=true,tiles_per_worker=tpw),U)
end
x=randn(MersenneTwister(9),size(Hs,1)); x/=norm(x); ref=Hs*x
times=Dict(k=>Float64[] for k in keys(variants)); y=similar(x)
for (k,A) in variants; mul!(y,A,x); end
for r in 1:9, (k,A) in variants; t=@elapsed mul!(y,A,x); push!(times[k],t); end
for k in keys(variants)
    A=variants[k]
    println(k," ntiles=",length(A.full.tiles)," median=",median(times[k])," min=",minimum(times[k])," err=",norm(A*x-ref))
end
