using SO5DQCP, LinearAlgebra
BLAS.set_num_threads(1)
t0=time(); s=SO5DQCP.build_sector(9); println("build_seconds=",time()-t0)
t0=time(); U=SO5DQCP.compact_isometry(s); println("isometry_seconds=",time()-t0)
println("dim=",s.dim," compact=",U.compact_dimension," ngroups=",length(s.groups)," nchannels=",length(s.channels))
println("orbit work sum=",sum(length(o.q)+size(o.q,1) for o in U.orbits;init=0))
A=SO5DQCP.BlockAction(s,1.0,1.0;parallel=true)
costs=[sum((2.0*size(t.left,1)*size(t.left,2)*size(t.right,2)+2.0*size(t.left,1)*size(t.right,2)*size(t.right,1) for t in ts);init=0.0) for ts in A.owners]
println("ngroups owners=",length(A.owners)," total cost=",sum(costs)," maxcost=",maximum(costs)," mincost=",minimum(costs))
println("ntiles=",length(A.tiles)," layout bins=",length(A.layouts)," contr bins=",length(A.contractions))
println("layoutcost total=",sum(sum(SO5DQCP.channel_size(s.channels[ci]) for (ci,_,_) in g.placements;init=0) for g in s.groups))
