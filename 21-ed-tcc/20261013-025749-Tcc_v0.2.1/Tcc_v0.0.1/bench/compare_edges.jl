using Serialization
a, b = ARGS[1], ARGS[2]; worst = 0.0
for f in sort(filter(x -> endswith(x, ".jls"), readdir(a)))
    x = open(deserialize, joinpath(a, f)); y = open(deserialize, joinpath(b, f))
    eo = maximum(maximum(abs.(p - q)) / max(1, maximum(abs.(p))) for (p, q) in zip(x.overlaps, y.overlaps))
    eg = maximum(abs.(x.image_gram - y.image_gram)) / max(1, maximum(abs.(x.image_gram)))
    global worst = max(worst, eo, eg); println(rpad(f, 22), " overlaps ", eo, "  gram ", eg)
end
println("WORST ", worst, worst < 1e-10 ? " PASS" : " FAIL")
