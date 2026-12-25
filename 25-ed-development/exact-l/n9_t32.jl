using SO5DQCP, LinearAlgebra, Random, Statistics
BLAS.set_num_threads(1)
const J=SO5DQCP
t0=time(); s=J.build_sector(9); U=J.compact_isometry(s); println("build+iso seconds=",time()-t0)
Hs=J.hamiltonian(s,-0.915;compact=true,isometry=U)
P0=J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true)
P2=J.CompactAction(J.BlockAction(s,1.0,-0.915;parallel=true,tiles_per_worker=2),U)
Pg=J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,layout_parallel_dim=typemax(Int))
x=randn(MersenneTwister(9),size(Hs,1)); x/=norm(x); ref=Hs*x
function bench(A,reps)
    y=similar(x); mul!(y,A,x); err=norm(y-ref)
    ts=[@elapsed(mul!(y,A,x)) for _ in 1:reps]
    (median=median(ts),min=minimum(ts),err=err)
end
println("serial    ",bench(Hs,3))
println("default   ",bench(P0,9))
println("tiles2    ",bench(P2,9))
println("nogather  ",bench(Pg,5))
A=P0.full
costs=[sum((2.0*size(t.left,1)*size(t.left,2)*size(t.right,2)+2.0*size(t.left,1)*size(t.right,2)*size(t.right,1) for t in ts);init=0.0) for ts in A.owners]
tilecost=[costs[t.group]*length(t.rows)/size(A.outputs[t.group],1) for t in A.tiles]
layoutcost=[sum(J.channel_size(s.channels[ci]) for (ci,_,_) in g.placements;init=0) for g in s.groups]
for k in (16,32)
    Ak=J.BlockAction(A.sector,A.inputs,A.outputs,A.owners,true,A.tiles,J.action_bins(tilecost,k),J.action_bins(layoutcost,k);layout_parallel_dim=1)
    Ck=J.CompactAction(Ak,U;orbit_parallel_work=1)
    println("bins=$k    ",bench(Ck,5))
end
A2=P2.full
println("tiles2 ntiles=",length(A2.tiles)," default ntiles=",length(A.tiles))
