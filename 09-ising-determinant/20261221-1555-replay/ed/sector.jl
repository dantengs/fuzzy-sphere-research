# From ising-stream-ed 08bbc86274f7e2acbdee350f3c11558f41e658e9
# experiments/ising_even_ed/sector.jl through trials(), unmodified.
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
