# From ising-stream-ed 08bbc86274f7e2acbdee350f3c11558f41e658e9
# experiments/ising_even_ed/sector.jl through assemble(). Trial states below use the new basis.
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
    dims.scalar >= 4 || error("too few scalar states")
    bs = Basis(fixed_m(n), [1], [GetFlavPermQNOffd(n,2,[2,1])])
    bs.dim == dims.plus || error("incomplete X-even basis")
    H = dense(bs, hamiltonian(n,p))
    L2 = dense(bs, GetL2Terms(n,2))
    (; bs, H, L2, dims)
end

# Full z-spin Fock vectors use row 1+mask. Bits increase in creation
# order, up then down within each orbital. D_k has k minus columns at
# their original positions. Its z-spin amplitude is the sum of signs
# over all k-subsets, divided by sqrt(2^n binomial(n,k)).
function onsite(n,k)
    choices = [f for f in 0:((1<<n)-1) if count_ones(f)==k]
    d = zeros(1<<(2n))
    for down in 0:((1<<n)-1)
        mask = sum(1 << (2i + ((down>>i)&1)) for i in 0:n-1)
        signs = sum(isodd(count_ones(f & down)) ? -1 : 1 for f in choices)
        d[1+mask] = signs / sqrt(2.0^n * binomial(n,k))
    end
    d
end

# d_{i,s} = (c_{i,up} + s c_{i,down})/sqrt(2). Count occupied modes
# below the inserted/removed bit to retain all fermionic signs.
function mode_action(psi,i,s,create)
    out = zero(psi)
    for r in eachindex(psi)
        iszero(psi[r]) && continue
        mask = r-1
        for spin in 0:1
            bit = 1 << (2*(i-1)+spin)
            iszero(mask & bit) == create || continue
            sign = isodd(count_ones(mask & (bit-1))) ? -1 : 1
            out[1+xor(mask,bit)] += psi[r]*sign*(spin==0 ? 1 : s)/sqrt(2.0)
        end
    end
    out
end

orbital_pairs(n) = [(i,k) for i in 1:n for k in (i+1):n]

# In the ordered wedge i<k, the normalized pair CG coefficient is
# sqrt(2) CG(j m_i,j m_k|J M). The sum of its outer products over M
# is the spectral projector of the pair Casimir. For j=2 the wedge
# contains J=1,3, so the two projectors are linear polynomials in L².
function pair_projectors(n,pairs)
    n == 5 || error("pair angular momentum")
    row = Dict(pair=>r for (r,pair) in enumerate(pairs))
    lp = zeros(length(pairs),length(pairs))
    for (r,(i,k)) in enumerate(pairs)
        if i+1 < k
            lp[row[(i+1,k)],r] = sqrt(i*(n-i))
        end
        if k < n
            lp[row[(i,k+1)],r] = sqrt(k*(n-k))
        end
    end
    m = [i+k-(n+1) for (i,k) in pairs]
    l2 = lp'*lp + Diagonal(m .* (m .+ 1))
    p1,p3 = (12I-l2)/10,(l2-2I)/10
    for (p,rank) in ((p1,3),(p3,7))
        max(norm(p*p-p),abs(tr(p)-rank),norm(lp*p-p*lp)) < 1e-12 ||
            error("pair projector")
    end
    norm(p1*p3) < 1e-12 || error("pair sectors")
    p1,p3
end

# P[(a,b),(c,d)] multiplies d†_{a,-} d†_{b,-} d_{d,+} d_{c,+}.
function pair_transfer(psi,pairs,P)
    out = zero(psi)
    for (j,(c,d)) in enumerate(pairs)
        holes = mode_action(mode_action(psi,c,1,false),d,1,false)
        for (i,(a,b)) in enumerate(pairs)
            iszero(P[i,j]) && continue
            out .+= P[i,j] .* mode_action(mode_action(holes,b,-1,true),a,-1,true)
        end
    end
    out
end

function trials(bs,n)
    d,d2,d4 = onsite(n,0),onsite(n,2),onsite(n,4)
    pairs = orbital_pairs(n)
    p1,p3 = pair_projectors(n,pairs)
    b1 = pair_transfer(d,pairs,p1)/sqrt(3)
    b3 = pair_transfer(d,pairs,p3)/sqrt(7)
    norm(hcat(b1,b3)'*hcat(b1,b3)-I) < 1e-12 || error("pair normalization")
    norm((sqrt(3)*b1+sqrt(7)*b3)/sqrt(10)-d2) < 1e-12 ||
        error("pair completeness or in-place signs")
    bp = (sqrt(7)*b1-sqrt(3)*b3)/sqrt(10)
    # Only the pair transfer (2,3)->(1,4) makes this determinant.
    # L²[(1,4),(2,3)]=2 sqrt(6). Reordering gives a minus sign,
    # both filled doublets together give +1, and orbital 5 is up.
    anchor = 3 | (3<<6) | (1<<8)
    abs(bp[1+anchor]-sqrt(2/35)) < 1e-12 || error("off-site phase")
    raw = hcat(d,d2,d4,bp)
    norm(raw'*raw-I) < 1e-12 || error("Fock normalization")
    v = zeros(bs.dim,4)
    for (r,amp) in enumerate(eachrow(raw))
        all(iszero,amp) && continue
        mask = r-1
        count_ones(mask)==n || error("trial number")
        sum((2i-n+1)*count_ones((mask>>(2i)) & 3) for i in 0:n-1)==0 ||
            error("trial magnetic quantum number")
        k = GetConfId(bs.cfs,mask)
        row = bs.cfgr[k]
        row > 0 || error("trial exchange sector")
        w = conj(bs.cffac[k])
        abs(imag(w)) < 1e-13 || error("complex phase")
        v[row,:] .+= real(w) .* amp
    end
    norm(v'*v-I) < 1e-10 || error("projected trial normalization")
    v
end

