include(raw"X:\research\fuzzy sphere\DQCP\fuzzysphere_template_src\src\Tcc.jl"); using .Tcc, FuzzifiED
FuzzifiED.SilentStd = true
for N in (6, 7)
  q = [GetNeQNDiag(4N), GetLz2QNDiag(N, 4), GetFlavQNDiag(N, 4, [1, 0, -1, 0]), GetFlavQNDiag(N, 4, [0, 1, 0, -1], 2)]
  println("N=$N full (Lz=0, SzA=SzB=0) dim ", Confs(4N, [2N, 0, 0, 0], q).ncf)
end
