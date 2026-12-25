using Serialization
B = raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\reg"
a = deserialize(joinpath(B, "dbg_a.jls"))
for v in ("v010", "v011")
  G = deserialize(joinpath(B, v, "N4", "golden.jls"))
  for k in ("g2_02", "kk_22")
    println(v, " ", k, " |overl| ", maximum(maximum(abs.(abs.(p) - abs.(q))) for (p, q) in zip(a[k].overlaps, G.edges[k].overlaps)), " gram ", maximum(abs.(a[k].image_gram - G.edges[k].image_gram)))
  end
end
G = deserialize(joinpath(B, "v010", "N4", "golden.jls"))
display(round.(G.edges["g2_02"].overlaps[1][1:4,1:4]; digits=5)); println()
display(round.(a["g2_02"].overlaps[1][1:4,1:4]; digits=5)); println()
