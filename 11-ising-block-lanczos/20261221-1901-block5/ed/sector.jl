# FuzzifiED sector adapted from blob e298d87dea1fcf738f5adb01c0f6695d6553087f.
# Fixed Ne=N in N orbitals of spin s=(N-1)/2. Zero-based i carries 2m=2i-N+1.
import FuzzifiED
using FuzzifiED: Confs, Basis, GetNeQNDiag, GetLz2QNDiag, GetFlavPermQNOffd,
    GetConfId, GetDenIntTerms, GetPolTerms, GetL2Terms, Operator, OpMat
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
    dims.scalar > 0 || error("empty scalar sector")
    bs = Basis(fixed_m(n), [1], [GetFlavPermQNOffd(n,2,[2,1])])
    bs.dim == dims.plus || error("incomplete X-even basis")
    H = dense(bs, hamiltonian(n,p))
    L2 = dense(bs, GetL2Terms(n,2))
    (; bs, H, L2, dims)
end

# Return every state in ker L² at M=0, without an energy cutoff.
function diagonalize(b)
    angular_s = @elapsed begin
        l,q = eigen(Symmetric(b.L2))
        minimum(l) >= -1e-9 || error("negative L²")
        z = q[:,abs.(l) .<= 1e-9]
        size(z,2) == b.dims.scalar || error("scalar count")
        block = Symmetric(z' * b.H * z)
    end
    h_diag_s = @elapsed begin
        e,u = eigen(block)
    end
    (; e,z,u,angular_s,h_diag_s)
end

# The timed kernel ends at the dense eigenpairs of the restricted H.
# No reference trial, auxiliary operators or verification occur here.
function pure_ed(n,p)
    ed_build_s = @elapsed b = assemble(n,p)
    s = diagonalize(b)
    stages = (; ed_build_s,s.angular_s,s.h_diag_s)
    (; b,s,stages)
end

# Independent occupation-space audit. Modes are one-based, ordered
# up,down per orbital. Signed operators are supplied in ACTION order:
# -i removes i, +i creates i. Fermion signs count occupied lower bits.
function act(mask,ops...)
    sign = 1
    for op in ops
        bit = 1 << (abs(op)-1)
        iszero(mask & bit) == (op > 0) || return (0,0)
        isodd(count_ones(mask & (bit-1))) && (sign = -sign)
        mask = xor(mask,bit)
    end
    mask,sign
end

function masks(n,M)
    [x for x in 0:((1 << (2n))-1) if count_ones(x)==n &&
        sum((2i-n+1)*count_ones((x >> (2i)) & 3) for i in 0:n-1) == 2M]
end

# Unlike-flavor pair states c†_{i,up} c†_{k,down}|0> use the full
# tensor product (i,k), i running fastest. Build J projectors as
# interpolation polynomials in the pair Casimir instead of using CG tables.
function ordered_pair(n,p)
    id = Matrix{Float64}(I,n,n)
    lp = diagm(-1 => [sqrt(i*(n-i)) for i in 1:n-1])
    raise = kron(id,lp)+kron(lp,id)
    m = [i+k-n-1 for k in 1:n for i in 1:n]
    l2 = raise' * raise + Diagonal(m .* (m .+ 1))
    v = zeros(n^2,n^2)
    for (j,w) in ((n-1,p.V0),(n-2,p.V1))
        P = Matrix{Float64}(I,n^2,n^2)
        for k in 0:n-1
            j == k && continue
            P = P * (l2-k*(k+1)*I) / (j*(j+1)-k*(k+1))
        end
        max(abs(tr(P)-(2j+1)),norm(P*P-P),norm(P-P')) < 1e-11 ||
            error("ordered pair projector")
        v .+= w .* P
    end
    v
end

function fock_matrices(n,p,states)
    one = masks(n,1)
    row = Dict(x=>i for (i,x) in enumerate(states))
    up = Dict(x=>i for (i,x) in enumerate(one))
    pair = ordered_pair(n,p)
    d = length(states)
    H,X = zeros(d,d),zeros(d,d)
    Lp = zeros(length(one),d)
    upbits = sum(1 << (2i) for i in 0:n-1)
    for (j,x) in enumerate(states)
        xu,xd = x & upbits,(x >> 1) & upbits
        X[row[(xu << 1) | xd],j] = isodd(count_ones(xu & xd)) ? -1 : 1
        for i in 1:n, f in 0:1
            a = 2i-f
            y,s = act(x,-a,2i-(1-f))
            s == 0 || (H[row[y],j] -= p.h*s)
            i == n && continue
            y,s = act(x,-a,a+2)
            s == 0 || (Lp[up[y],j] += sqrt(i*(n-i))*s)
        end
        for c in 1:n, k in 1:n, a in 1:n
            b = c+k-a
            1 <= b <= n || continue
            y,s = act(x,-(2c-1),-2k,2b,2a-1)
            s == 0 || (H[row[y],j] += s*pair[a+n*(b-1),c+n*(k-1)])
        end
    end
    (; H,X,L2=Lp'*Lp)
end

# Embed FuzzifiED's X-even basis into the unprojected fixed-Ne,M=0
# space. Verify D and O1 in the latter before symmetry reduction.
function audit_and_trial(b,s,n,p)
    states = masks(n,0)
    length(states) == b.dims.full || error("M0 count")
    f = fock_matrices(n,p,states)
    R = zeros(length(states),b.bs.dim)
    D = zeros(length(states))
    o = similar(D)
    upbits = sum(1 << (2i) for i in 0:n-1)
    for (i,x) in enumerate(states)
        k = GetConfId(b.bs.cfs,x)
        j = b.bs.cfgr[k]
        w = b.bs.cffac[k]
        j > 0 && abs(imag(w)) < 1e-13 || error("basis representation")
        R[i,j] = real(w)
        singly = all(count_ones((x >> (2t)) & 3) == 1 for t in 0:n-1)
        D[i] = singly ? inv(sqrt(2.0^n)) : 0.0
        mz = 2*count_ones(x & upbits)-n
        o[i] = (mz^2-n)/(2*sqrt(binomial(n,2)))
    end
    d = R'*D
    O = R'*(o .* R)
    u = s.z*s.u
    F = R*u
    eigen_err = f.H*F-F*Diagonal(s.e)
    eigen_residuals = [norm(v) for v in eachcol(eigen_err)]
    checks = (;
        basis_orthogonality=norm(R'*R-I),
        exchange_residual=norm(f.X*R-R),
        representation_H=norm(f.H*R-R*b.H),
        representation_L2=norm(f.L2*R-R*b.L2),
        representation_O=norm(o .* R-R*O),
        commutator=norm(b.L2*b.H-b.H*b.L2),
        orthogonality=norm(F'*F-I),
        eigen_residual=norm(eigen_err),
        angular_residual=norm(f.L2*F),
        fuzzified_residual=norm(b.H*u-u*Diagonal(s.e)),
        trial_embedding=norm(R*d-D),
        trial_norm=norm(hcat(d,O*d)'*hcat(d,O*d)-I),
        trial_moment=abs(dot(d,b.H*d)-((2n-3)*p.V1/2-p.h*n)))
    maximum(values(checks)) <= 1e-9 || error("occupation-space audit")
    diagnostics = (; dim_M0=b.dims.full,dim_M0_plus=b.dims.plus,
                    dim_scalar=b.dims.scalar,checks...,eigen_residuals)
    (; H=b.H,d,O,u,diagnostics)
end
