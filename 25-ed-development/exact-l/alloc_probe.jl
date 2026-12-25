using SO5DQCP, LinearAlgebra
BLAS.set_num_threads(1)
s=SO5DQCP.build_sector(6); U=SO5DQCP.compact_isometry(s)
P=SO5DQCP.hamiltonian(s,-0.915;compact=true,isometry=U,parallel=true)
x=randn(size(P,1)); y=similar(x); mul!(y,P,x)
A=P.full; xf=randn(s.dim)
g()=Threads.@threads :dynamic for b in eachindex(A.layouts); SO5DQCP.gather_layout!(A.inputs,A.sector,xf,A.layouts[b]); end
gs()=Threads.@threads :static for b in eachindex(A.contractions); for ti in A.contractions[b]; SO5DQCP.contract_tile!(A,A.tiles[ti]); end; end
gd()=Threads.@threads :dynamic for b in eachindex(A.contractions); for ti in A.contractions[b]; SO5DQCP.contract_tile!(A,A.tiles[ti]); end; end
muld()=Threads.@threads :dynamic for b in 1:4; nothing; end
muls()=Threads.@threads :static for b in 1:4; nothing; end
for f in (g,gs,gd,muld,muls); f(); end
println("warmed gather bins bytes=", @allocated g())
println("warmed contract static bytes=", @allocated gs())
println("warmed contract dynamic bytes=", @allocated gd())
println("empty dynamic bytes=", @allocated muld())
println("empty static bytes=", @allocated muls())
# time static vs dynamic contract
using Statistics
ts=[@elapsed(gs()) for _ in 1:50]; td=[@elapsed(gd()) for _ in 1:50]
println("contract static median=",median(ts)," dynamic median=",median(td))
