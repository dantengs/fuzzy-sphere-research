using Serialization, Printf
root = "/nfs/work/researcher/Tcc_XY_Missing_20261017/stageB/half"
println("N,insertion,rank,source_col,P,G11,G12,G22,C11,C12,C22,nt")
for N in 5:10, ins in ("gamma2", "singlet", "tensorG"), l in 0:4
    p = joinpath(root, "N$N", "edges", "half_$(ins)_L$(l).ckpt", "payload.jls")
    isfile(p) || continue
    e = deserialize(p)
    O = e.overlaps; P = length(O); G = e.image_gram
    for s in axes(O[1], 2)
        g(p_, q_) = (p_ <= P && q_ <= P) ? G[p_, q_, s] : 0.0
        c(p_, q_) = (p_ <= P && q_ <= P) ? sum(O[p_][:, s] .* O[q_][:, s]) : 0.0
        @printf("%d,%s,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d\n", N, ins, l, s, P, g(1,1), g(1,2), g(2,2), c(1,1), c(1,2), c(2,2), size(O[1],1))
    end
end
