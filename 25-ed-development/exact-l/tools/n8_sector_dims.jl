# Sector dimensions for the N=8 four-sector pipeline (cheap: basis only).
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector

ctx = O5Vector.ExactLContext(8)
for (name, L, q1, parity) in (("scalar", 0, 0, 0), ("descendant", 1, 0, 0),
                              ("stress", 2, 0, 0), ("vector", 0, 1, 1))
    t = @elapsed sp = O5Vector.build_exact_l_space(8; L = L, M = 0, q1 = q1, q2 = 0,
                                                   parity = parity, context = ctx)
    println(rpad(name, 12), " L=", L, " q1=", q1, " parity=", parity,
            "  dim=", length(sp), "   (", round(t, digits = 2), " s)")
end
