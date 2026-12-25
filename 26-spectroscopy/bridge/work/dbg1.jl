using Serialization, LinearAlgebra
B = raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\reg"
for N in (4, 6)
    a = open(deserialize, joinpath(B, "v010", "N$N", "golden.jls")); b = open(deserialize, joinpath(B, "v011", "N$N", "golden.jls"))
    for nm in sort(collect(keys(a.edges)))
        A = a.edges[nm]; C = b.edges[nm]
        mo = [maximum(abs.(abs.(x) - abs.(y))) for (x, y) in zip(A.overlaps, C.overlaps)]
        mg = maximum(abs.(abs.(A.image_gram) - abs.(C.image_gram)))
        println("N$N $nm size=$(size(A.overlaps[1])) overl=$(mo) gram=$mg")
    end
    for L in 0:2
        f(v) = open(deserialize, joinpath(B, v, "N$N", "spec_full", "blocks", "s0_s0_L$L", "eig.ckpt", "payload.jls"))
        p = f("v010"); q = f("v011")
        O = abs.(p.vectors' * q.vectors)
        println("N$N L$L dim=$(p.dim) nvec=$(size(p.vectors,2)) |diag overlap| min=", minimum(diag(O)), " E=", round.(p.energy; digits=6))
    end
end
