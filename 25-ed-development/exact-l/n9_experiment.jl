using SO5DQCP, LinearAlgebra, Random, Statistics
BLAS.set_num_threads(1)
const J=SO5DQCP
t0=time(); s=J.build_sector(9); U=J.compact_isometry(s); println("build+iso seconds=",time()-t0)
Hs=J.hamiltonian(s,-0.915;compact=true,isometry=U)
P0=J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true)
Pg=J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,layout_parallel_dim=typemax(Int))
Po=J.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true,orbit_parallel_work=typemax(Int))
P2=J.CompactAction(J.BlockAction(s,1.0,-0.915;parallel=true,tiles_per_worker=2),U)
x=randn(MersenneTwister(9),size(Hs,1)); x/=norm(x)
ref=Hs*x
function bench(A,reps)
    y=similar(x); mul!(y,A,x)
    err=norm(y-ref)
    ts=[@elapsed(mul!(y,A,x)) for _ in 1:reps]
    (median=median(ts),min=minimum(ts),err=err)
end
println("serial       ",bench(Hs,3))
println("par default  ",bench(P0,5))
println("par nogather ",bench(Pg,5))
println("par noorbit  ",bench(Po,5))
println("par tiles2   ",bench(P2,5))
A=P0.full
costs=[sum((2.0*size(t.left,1)*size(t.left,2)*size(t.right,2)+2.0*size(t.left,1)*size(t.right,2)*size(t.right,1) for t in ts);init=0.0) for ts in A.owners]
tilecost=[costs[t.group]*length(t.rows)/size(A.outputs[t.group],1) for t in A.tiles]
layoutcost=[sum(J.channel_size(s.channels[ci]) for (ci,_,_) in g.placements;init=0) for g in s.groups]
println("ntiles=",length(A.tiles)," sumcost=",sum(costs)," layoutcost=",sum(layoutcost))
for k in (1,2,4,8)
    Ak=J.BlockAction(A.sector,A.inputs,A.outputs,A.owners,true,A.tiles,J.action_bins(tilecost,k),J.action_bins(layoutcost,k);layout_parallel_dim=1)
    Ck=J.CompactAction(Ak,U;orbit_parallel_work=1)
    println("par bins=$k   ",bench(Ck,3))
end
xf=randn(s.dim)
J.gather!(A,xf)
ts=[@elapsed(J.gather!(A,xf)) for _ in 1:5]; println("gather serial median=",median(ts))
for k in (1,2,4,8)
    bins=J.action_bins(layoutcost,k)
    f()=Threads.@threads :dynamic for b in eachindex(bins); J.gather_layout!(A.inputs,A.sector,xf,bins[b]); end
    f(); ts=[@elapsed(f()) for _ in 1:5]
    println("gather bins=$k median=",median(ts))
end
