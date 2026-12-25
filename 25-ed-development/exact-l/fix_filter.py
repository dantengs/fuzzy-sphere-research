import io
p = r"X:\research\fuzzy-sphere-physics-core-kimi\models\O5Vector\src\flavor_hw_iter.jl"
text = io.open(p, encoding="utf-8", newline="").read()
old = """    T = promote_type(eltype(A), eltype(B))
    prev = T.(B)
    cur = alpha .* _spmm(A, prev) .+ beta .* prev
    degree == 0 && return prev
    degree == 1 && return cur
    next = similar(cur)
    for _ in 2:degree
        _spmm!(next, A, cur)
        @inbounds @simd for i in eachindex(next)
            next[i] = 2 * (alpha * next[i] + beta * cur[i]) - prev[i]
        end
        prev, cur, next = cur, next, prev
    end
    cur
end"""
new = """    T = promote_type(eltype(A), eltype(B))
    prev = T.(B)
    cur = alpha .* _spmm(A, prev) .+ beta .* prev
    # Normalise so phi(center) = 1: T_d(x(center)) = cosh(d*acosh(xc)).
    xc = abs((2 * center - lo - hi) / (hi - lo))
    scale = degree == 0 ? 1.0 : cosh(degree * acosh(xc))
    degree == 0 && return prev
    degree == 1 && return cur ./ scale
    next = similar(cur)
    for _ in 2:degree
        _spmm!(next, A, cur)
        @inbounds @simd for i in eachindex(next)
            next[i] = 2 * (alpha * next[i] + beta * cur[i]) - prev[i]
        end
        prev, cur, next = cur, next, prev
    end
    cur ./ scale
end"""
assert text.count(old) == 1, "old not found"
text = text.replace(old, new)
io.open(p, "w", encoding="utf-8", newline="").write(text)
print("patched")
