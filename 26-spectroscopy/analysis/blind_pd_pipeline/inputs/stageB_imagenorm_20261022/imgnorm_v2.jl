# Image norms of stageB OPE edges: G = <O_p x|O_q x> (full Hilbert space) and C = captured Gram on the saved
# production target modes, per source column.  Used by blind v0.3.2 for the A1 truncation bound.
using Serialization, Printf
root = "/nfs/work/researcher/Tcc_XY_Missing_20261017/stageB"
println("sector,N,insertion,rank,source_col,P,nt,G11,G12,G22,C11,C12,C22,ckpt_sha256")
for (sec, Ns) in (("half", 5:10), ("11", 5:7)), N in Ns, ins in ("gamma2", "singlet", "tensorG"), l in 0:4
    d = joinpath(root, sec, "N$N", "edges", "$(sec)_$(ins)_L$(l).ckpt")
    isdir(d) || continue
    e = deserialize(joinpath(d, "payload.jls")); sha = strip(read(joinpath(d, "sha256.txt"), String))
    O = e.overlaps; P = length(O); G = e.image_gram
    for s in axes(O[1], 2)
        g(a, b) = (a <= P && b <= P) ? G[a, b, s] : 0.0
        c(a, b) = (a <= P && b <= P) ? sum(O[a][:, s] .* O[b][:, s]) : 0.0
        @printf("%s,%d,%s,%d,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%s\n", sec, N, ins, l, s, P, size(O[1], 1),
                g(1,1), g(1,2), g(2,2), c(1,1), c(1,2), c(2,2), sha)
    end
end
