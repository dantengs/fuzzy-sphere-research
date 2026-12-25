using Serialization
B = raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\reg"
a = deserialize(joinpath(B, "dbg_a.jls")); b = deserialize(joinpath(B, "dbg_b.jls")); c = deserialize(joinpath(B, "dbg_c.jls"))
for (n, x) in (("b", b), ("c", c))
  println(n, " nt ", a["nt"], " ", x["nt"])
  for k in ("g2_02", "kk_22")
    println(n, " ", k, " overl ", maximum(maximum(abs.(p - q)) for (p, q) in zip(a[k].overlaps, x[k].overlaps)), " gram ", maximum(abs.(a[k].image_gram - x[k].image_gram)))
  end
  println(n, " t2coef equal ", a["t2coef"] == x["t2coef"], " kk equal ", a["kkcoef"] == x["kkcoef"])
end
