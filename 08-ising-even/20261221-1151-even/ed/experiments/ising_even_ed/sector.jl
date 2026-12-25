# Fixed Ne=N in N orbitals of spin s=(N-1)/2. Orbital i carries 2m=2i-N+1.
import FuzzifiED
using FuzzifiED: Confs, Basis, GetNeQNDiag, GetLz2QNDiag, GetFlavPermQNOffd,
    GetConfId, GetDenIntTerms, GetPolTerms, GetL2Terms, GetIntMatrix, Operator, OpMat
using LinearAlgebra

const target = (h=3.160, V0=9.5, V1=2.0)

# Independent coefficient count for the identity and flavor exchange X.
# In the local empty, single and double spaces, tr X is 1, 0 and -1.
function dimensions(n)
    counts = Dict((0,0) => (1,1))
    for i in 0:n-1
        next = empty(counts)
        for ((k,m),(a,b)) in counts, r in 0:2
            k+r <= n || continue
            index = (k+r, m + (2i-n+1)*r)
            f,g = get(next,index,(0,0))
            next[index] = (f + (r == 1 ? 2a : a), g + (1-r)*b)
        end
        counts = next
    end
    full,x = counts[(n,0)]
    plus = (full+x) ÷ 2
    # Integer L at half filling. Each L>0 multiplet contributes one M=1 state.
    scalar = plus - sum(get(counts,(n,2),(0,0))) ÷ 2
    (; full, plus, scalar)
end

function fixed_m(n)
    Confs(2n, [n,0], [GetNeQNDiag(2n),GetLz2QNDiag(n,2)])
end

function dense(bs, terms)
    op = Operator(bs,bs,terms; red_q=0, sym_q=0)
    a = Matrix(OpMat(op; type=Float64))
    norm(a-a') <= 1e-10 || error("non-Hermitian operator")
    a
end

polarization(n) = GetPolTerms(n,2,[0 1;1 0])
function hamiltonian(n, p)
    # Ordered up/down pair, no 1/2 or vacuum/field energy shift.
    u = GetDenIntTerms(n,2,[p.V0,p.V1],[1 0;0 0],[0 0;0 1])
    u - p.h * polarization(n)
end

function assemble(n, p)
    dims = dimensions(n)
    dims.scalar >= 2 || error("fewer than two scalar states")
    bs = Basis(fixed_m(n), [1], [GetFlavPermQNOffd(n,2,[2,1])])
    bs.dim == dims.plus || error("incomplete X-even basis")
    H = dense(bs, hamiltonian(n,p))
    L2 = dense(bs, GetL2Terms(n,2))
    (; bs, H, L2, dims)
end

function trials(bs, n)
    # D is the filled +x determinant. P flips two distinct occupied orbitals
    # to -x, with equal positive amplitude in ascending creation order.
    v = zeros(bs.dim,2)
    for bits in 0:((1<<n)-1)
        mask = sum(1 << (2i + ((bits>>i)&1)) for i in 0:n-1)
        k = GetConfId(bs.cfs,mask)
        row = bs.cfgr[k]
        row > 0 || continue
        d = conj(bs.cffac[k]) / sqrt(2.0^n)
        abs(imag(d)) <= 1e-13 || error("complex phase")
        # Sum of sign_i sign_j for i<j, with up/down signs +1/-1.
        pair = ((n-2*count_ones(bits))^2 - n) / (2*sqrt(binomial(n,2)))
        v[row,1] += real(d)
        v[row,2] += real(d)*pair
    end
    norm(v'*v-I) <= 1e-10 || error("trial normalization")
    v
end

function spectrum(n,p)
    a = assemble(n,p)
    l,q = eigen(Symmetric(a.L2))
    minimum(l) >= -1e-9 || error("negative L^2")
    z = q[:,abs.(l) .<= 1e-9]
    size(z,2) == a.dims.scalar || error("scalar dimension")
    e,b = eigen(Symmetric(z'*a.H*z))
    u = z*b
    angular = norm(a.L2*u)
    residual = norm(a.H*u-u*Diagonal(e))
    orth = norm(u'*u-I)
    max(angular,residual) <= 1e-9 && orth <= 1e-10 || error("scalar eigensystem")
    (; a, e, u, angular, residual, orth)
end

# Numerical clusters only. Include all partners, even beyond the two targets.
function cluster(e, index, residual, orth)
    scale = max(1.0,maximum(abs,e))
    eta = residual + scale*(orth + 10*length(e)*eps(Float64))
    distances = abs.(e .- e[index])
    any(d -> 2*eta < d <= 4*eta, distances) && error("ambiguous cluster boundary")
    findall(<=(2*eta),distances)
end

# Every Ne=N multiplet has integer L and contributes M=0. This independent
# check drops both X and L restrictions and counts each multiplet once.
function global_check(n,p)
    bs = Basis(fixed_m(n))
    bs.dim == dimensions(n).full || error("incomplete M=0 basis")
    H = dense(bs,hamiltonian(n,p))
    e,u = eigen(Symmetric(H))
    residual = norm(H*u-u*Diagonal(e))
    orth = norm(u'*u-I)
    residual <= 1e-9 && orth <= 1e-10 || error("global eigensystem")
    mult = length(cluster(e,1,residual,orth))
    (global_ground=e[1], global_multiplicity_M0=mult, global_residual=residual)
end

function finite(e, overlap, groups, beta)
    # W in the exact eigenbasis, shifted for range and Frobenius normalized.
    w = exp.((-beta/2) .* (e .- e[1])) .* overlap
    t = sum(abs2,w)
    w ./= sqrt(t)
    G = w'*w
    K = w'*(e .* w)
    trace_abs = exp(-beta*e[1])*t
    isfinite(trace_abs) && trace_abs > 0 || error("absolute trace out of range")

    # Thin SVD whitens the two columns without squaring their condition number.
    f = svd(w)
    f.S[2] > 1e-12 && isposdef(Symmetric(G)) || error("rank deficient projection")
    values,r = eigen(Symmetric(f.U'*(e .* f.U)))
    c = f.V * (Diagonal(1 ./ f.S)*r)
    phi = f.U*r
    gevp = norm(K*c-G*c*Diagonal(values)) / max(1.0,norm(K*c))
    max(gevp,norm(w*c-phi),norm(phi'*phi-I)) <= 1e-9 || error("GEVP check")
    minimum(values-e[1:2]) >= -1e-9 || error("variational lower limit")
    weights = [sum(abs2,phi[groups[i],i]) for i in 1:2]
    (; G,K, G_absolute=G*trace_abs, K_absolute=K*trace_abs,
       values,weights,gevp, gram_min=f.S[2]^2)
end

function solve(n, betas, p)
    start = time_ns()
    s = spectrum(n,p)
    spectrum_s = (time_ns()-start)*1e-9
    e = s.e
    v = trials(s.a.bs,n)
    overlap = s.u'*v
    norm(s.u*overlap-v) <= 1e-10 || error("incomplete trial support")
    groups = [cluster(e,i,s.residual,s.orth) for i in 1:2]
    groups[1] == groups[2] || isdisjoint(groups...) || error("overlapping clusters")
    trial_weights = [sum(abs2,overlap[g,j]) for g in groups, j in 1:2]
    support = svdvals(overlap[union(groups...),:])
    rows = [finite(e,overlap,groups,beta) for beta in betas]
    diagnostics = (dim_M0_plus=s.a.dims.plus, dim_scalar=s.a.dims.scalar,
        angular_residual=s.angular, eigen_residual=s.residual, orthogonality=s.orth,
        trial_weights=trial_weights, support_singular_values=support,
        gevp_residual=[r.gevp for r in rows], gram_min=[r.gram_min for r in rows])
    result = (; N=n, p..., beta=betas, energies=e[1:2],
        multiplicities=length.(groups), G=[r.G for r in rows], K=[r.K for r in rows],
        G_absolute=[r.G_absolute for r in rows], K_absolute=[r.K_absolute for r in rows],
        finite=[r.values for r in rows], weights=[r.weights for r in rows],
        valid=true, diagnostics)
    (; result, spectrum_s, solve_s=(time_ns()-start)*1e-9)
end
