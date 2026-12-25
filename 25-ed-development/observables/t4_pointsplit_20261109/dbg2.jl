include(joinpath(@__DIR__, "common.jl"))
N=4; g=0.95; cache=Dict()
nn, dd, c2 = build_terms(N)
Ht = SimplifyTerms(expand4(N, nn) - g * expand4(N, dd))
maps = PointSplit.MAPS(N)
SA = SimplifyTerms(RelabelOrbs(GetC2Terms(N, 2, :SU), maps[1]))
L2 = GetL2Terms(N, 4)
bs = bf_basis!(cache, N, (0, 0, 0))
Hm = spmat(bs, bs, Ht); SAm = spmat(bs,bs,SA); L2m = spmat(bs,bs,L2); Cm = spmat(bs,bs,SimplifyTerms(expand4(N,c2)))
println(size(Hm), " herm ", norm(Hm-Hm'), " [H,L2] ", norm(Hm*L2m-L2m*Hm), " [H,SA] ", norm(Hm*SAm-SAm*Hm), " [H,C] ", norm(Hm*Cm-Cm*Hm))
F = eigen(Symmetric(Matrix(Hm)))
for j in 1:12
  v = F.vectors[:,j]; println(round(F.values[j];digits=6), "  L2=", round(dot(v,L2m*v);digits=4), " SA=", round(dot(v,SAm*v);digits=4), " C2=", round(dot(v,Cm*v);digits=4))
end
