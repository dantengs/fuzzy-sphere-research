import FuzzifiED
using FuzzifiED: GetIntMatrix, GetDenIntTerms, GetPolTerms, GetL2Terms,
    Confs, GetNeQNDiag, GetLz2QNDiag, GetFlavPermQNOffd, GetRotyQNOffd,
    Basis, GetConfId, Operator, OpMat, GetEigensystem
using LinearAlgebra, Random

const labels = ["L0+", "L0-", "L1-", "L2-"]
const ell = [0, 0, 1, 2]
const times_ed = (0.08, 0.16, 0.32)
const blocks = ((1,1,[1]), (-1,1,[2,4]), (-1,-1,[3]))

function hamiltonian(n, h, v1)
    # Check the ordered pair kernel independently in each fixed-sum block.
    u = GetIntMatrix(n, [9.5, v1])
    for q in 0:2n-2
        a = collect(max(0,q-n+1):min(q,n-1))
        y = [sqrt(binomial(n-1,i)*binomial(n-1,q-i)) for i in a]
        z = (2 .* a .- q) .* y
        expected = 9.5 * (y*y') / dot(y,y)
        if !iszero(norm(z))
            expected += v1 * (z*z') / dot(z,z)
        end
        # Third index of GetIntMatrix is j (down), fourth inferred is i (up).
        actual = [u[b+1,q-b+1,q-i+1] for b in a, i in a]
        norm(actual-expected) < 1e-10 || error("pair normalization")
    end
    interaction = GetDenIntTerms(n, 2, [9.5,v1], [1 0;0 0], [0 0;0 1])
    interaction - h * GetPolTerms(n, 2, [0 1;1 0])
end

function boundary(bs, n, ids)
    s = (n-1)/2
    m = collect(0:n-1) .- s
    weights = hcat(normalize(ones(n)), normalize(m), normalize(3 .* m.^2 .- s*(s+1)))
    v = zeros(bs.dim, length(ids))
    for bits in 0:((1<<n)-1)
        signs = [1-2*((bits>>i)&1) for i in 0:n-1]
        mask = sum(1 << (2i+((bits>>i)&1)) for i in 0:n-1)
        k = GetConfId(bs.cfs, mask)
        row = bs.cfgr[k]
        row > 0 || continue
        amp = conj(bs.cffac[k]) / sqrt(2.0^n)
        abs(imag(amp)) < 1e-13 || error("complex basis phase")
        for (j,id) in enumerate(ids)
            v[row,j] += real(amp) * (id == 1 ? 1.0 : dot(signs,weights[:,id-1]))
        end
    end
    norm(v'*v-I) < 1e-10 || error("boundary parity or normalization")
    v
end

function operators(n, terms, x, ry, ids)
    cf = Confs(2n, [n,0], [GetNeQNDiag(2n),GetLz2QNDiag(n,2)])
    bs = Basis(cf, [x,ry], [GetFlavPermQNOffd(n,2,[2,1]),GetRotyQNOffd(n,2)])
    v = boundary(bs,n,ids)
    function build(t)
        op = Operator(bs,bs,t; red_q=0, sym_q=(n == 5 ? 0 : 1))
        mat = OpMat(op; type=Float64)
        n == 5 ? Matrix(mat) : mat
    end
    l2 = build(GetL2Terms(n,2))
    hv = l2*v
    norm(hv-v*Diagonal([ell[k]*(ell[k]+1) for k in ids])) < 1e-9 ||
        error("boundary angular momentum")
    build(terms), l2, v
end

function dense_low(h, l2, ids)
    norm(h-h') < 1e-10 && norm(l2-l2') < 1e-10 || error("Hermiticity")
    norm(h*l2-l2*h) < 1e-9 || error("orbital symmetry")
    d,q = eigen(Symmetric(l2))
    result = Dict{Int,Tuple{Float64,Float64}}()
    for id in ids
        target = ell[id]*(ell[id]+1)
        a = q[:,abs.(d .- target) .< 1e-8]
        isempty(a) && continue
        e,b = eigen(Symmetric(a'*h*a))
        z = a*b[:,1]
        result[id] = (first(e), max(norm(h*z-first(e)*z), norm(l2*z-target*z)))
    end
    result
end

function dense_time(h,v,beta)
    e,u = eigen(Symmetric(h))
    w = u * (exp.((-beta/2)*e) .* (u'*v))
    g,k = w'*w, w'*(h*w)
    direct = exp(-beta*h)*v
    gd,kd = v'*direct, v'*(h*direct)
    # Pairwise scales for each pair of columns, including symmetry zeros.
    # Keep absolute matrices here. Normalize only after assembling all four columns.
    all(isfinite, g) && all(isfinite, k) ||
        error("nonfinite projection")
    minimum(diag(g)) >= floatmin(Float64) ||
        error("nonpositive or subnormal metric")
    if !all(isfinite, gd) || !all(isfinite, kd) || minimum(diag(gd)) < floatmin(Float64)
        return g,k,Inf
    end
    r = 0.0
    for i in axes(g,1), j in axes(g,2)
        sg = sqrt(g[i,i])*sqrt(g[j,j])
        sk = sg * max(1.0, abs(k[i,i]/g[i,i]), abs(k[j,j]/g[j,j]))
        r = max(r, abs(g[i,j]-gd[i,j])/sg, abs(k[i,j]-kd[i,j])/sk)
        if i != j
            r = max(r, abs(g[i,j])/sg, abs(k[i,j])/sk)
        end
    end
    g,k,r
end
