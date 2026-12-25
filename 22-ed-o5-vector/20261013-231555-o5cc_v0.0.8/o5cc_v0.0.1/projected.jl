# v0.0.5: projected Lanczos as an alternative to the G3 penalty.
# The C2 spectrum on a block is a known finite integer set {C2(a,b) : a >= b >= 0, a + b <= n}, so
#     P_c = prod_{c' != c} (C2 - c') / (c - c')
# is the exact projector onto C2 = c.  [H, P_c] = 0, so a Krylov space started in range(P_c) stays
# there in exact arithmetic; rounding drift is removed by re-projecting every `s` steps.
# Solver: plain Krylov + full re-orthogonalisation + Rayleigh-Ritz (no restart), so the operator
# counts are exact: (Krylov dim) H applications + (deg P) C2 applications per projection.

c2_values(n) = sort(unique([(a * (a + 3) + b * (b + 1)) / 2 for a in 0:n for b in 0:a if a + b <= n]))

"""x -> P_c x (in place on a copy), applying the factors one by one with renormalisation."""
function c2_project(C, x, c, values; tmp=similar(x))
    y = copy(x)
    for cp in values
        abs(cp - c) < 1e-9 && continue
        mul!(tmp, C, y)
        @. y = (tmp - cp * y) / (c - cp)
        s = norm(y); s > 0 && (y ./= s)
    end
    y
end

function projected_lanczos(H, C, d, k, c, values; s=10, maxdim=400, tol=1e-10, seed=1, brk=1e-12, cres=Inf)
    V = zeros(d, 0); HV = zeros(d, 0)
    v = c2_project(C, randn(MersenneTwister(seed), d), c, values); v ./= norm(v)
    hcalls = 0; ccalls = length(values) - 1; t0 = time()
    E = Float64[]; res = Float64[]; Y = zeros(d, 0); stop = "maxdim"
    for j in 1:maxdim
        V = hcat(V, v); w = H(v); hcalls += 1; HV = hcat(HV, w)
        if j % s == 0
            w = c2_project(C, w, c, values); ccalls += length(values) - 1
        end
        # (with s > 1 the earlier Krylov vectors keep their rounding-level contamination, which
        #  Rayleigh-Ritz amplifies whenever a non-target state lies below the targets)
        n0 = norm(w)
        for _ in 1:2
            w .-= V * (V' * w)
        end
        if j >= k && (j % 5 == 0 || j == maxdim)
            G = Symmetric((V' * HV + HV' * V) / 2)
            F = eigen(G); E = F.values[1:k]; Y = V * F.vectors[:, 1:k]
            res = [norm(HV * F.vectors[:, i] - E[i] * Y[:, i]) for i in 1:k]
            maximum(res) < tol && (stop = "converged"; break)
        end
        nw = norm(w)
        # invariant-subspace breakdown (relative): with brk ~ 1e-7 the target multiplicity space is exhausted
        if nw < brk * max(n0, 1.0)
            G = Symmetric((V' * HV + HV' * V) / 2); F = eigen(G); kk = min(k, size(V, 2))
            E = F.values[1:kk]; Y = V * F.vectors[:, 1:kk]
            res = [norm(HV * F.vectors[:, i] - E[i] * Y[:, i]) for i in 1:kk]; stop = "breakdown"; break
        end
        v = w ./ nw
        # optional purity test of the next Krylov vector: once the target multiplicity space is exhausted
        # the new direction is projection noise and is no longer an eigenvector of C2 (one extra C2 call)
        if isfinite(cres)
            cv = C(v); ccalls += 1
            if norm(cv - c * v) > cres
                G = Symmetric((V' * HV + HV' * V) / 2); F = eigen(G); kk = min(k, size(V, 2))
                E = F.values[1:kk]; Y = V * F.vectors[:, 1:kk]
                res = [norm(HV * F.vectors[:, i] - E[i] * Y[:, i]) for i in 1:kk]; stop = "exhausted"; break
            end
        end
    end
    (; E, res, Y, hcalls, ccalls, seconds=time() - t0, krylov=size(V, 2), stop)
end
