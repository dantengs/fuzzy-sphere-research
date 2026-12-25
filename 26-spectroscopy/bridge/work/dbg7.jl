using FuzzifiED, SparseArrays, LinearAlgebra
FuzzifiED.SilentStd = true
N = 4; no = 8
d = GetDensityMod(N, 2, [1 0; 0 1])
for l in 0:2
  t = GetComponent(d, l, 0); println("l=$l nterms=$(length(t)) ", t[1:min(3,end)])
  bs = Basis(Confs(no, [2], [GetNeQNDiag(no)]))
  M = OpMat(Operator(bs, bs, SimplifyTerms(t))); println(" nel=", M.nel, " max=", maximum(abs.(M.elval); init=0))
end
println(FuzzifiED.ObsMomIncr)
