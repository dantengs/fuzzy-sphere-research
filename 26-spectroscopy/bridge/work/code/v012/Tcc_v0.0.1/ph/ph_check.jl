# Tcc_ph step 1: particle-hole map of one 2-flavour segment (N orbitals x 2 flavours).
#
#   P c^dag_o P^-1 = eta_o c_obar ,  obar = (-m, flavour flipped),  P|0> = |full>,
#   P maps ne -> 2N - ne and must preserve Lz, L^2 and the flavour SU(2) Casimir.
#
# The script fixes FuzzifiED's fermion-ordering convention from its own pairing matrix
# elements, scans the candidate phases eta, and for the covariant one reports
#   * P A P^-1 == A for Lz, L+, C2                       (covariance)
#   * P H_seg P^-1 == H_seg + const                         (single-segment interactions)
#   * P n_l[M] P^-1 == lambda n_l[M'] + const delta_l0       (density modes, every l)
#   * P Delta_l P^-1 == lambda Delta'_l                      (pairing modes, every l)
# in the number-only bases of every pair (ne, 2N-ne).  usage: julia ph_check.jl N
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, LinearAlgebra, SparseArrays, Printf
FuzzifiED.SilentStd = true
FuzzifiED.ElementType = ComplexF64   # mode components carry i^m phases (Tcc.jl sets Float64)

const N = parse(Int, ARGS[1]); const no = 2N; const s = (N - 1) / 2
const P0 = Tcc.segment_setup(N)
const lz2 = P0.qnd_pt[2].charge; const fl = P0.qnd_pt[3].charge
const partner = [only(findall(p -> lz2[p] == -lz2[o] && fl[p] == -fl[o], 1:no)) for o in 1:no]
const NEQ = [GetNeQNDiag(no)]
basis(ne) = Basis(Confs(no, [ne], NEQ))

function spmat(bsd, bsf, tms)
    M = OpMat(Operator(bsd, bsf, tms))          # red_q = 0, sym_q = 0: full matrix
    SparseMatrixCSC(M.dimf, M.dimd, M.colptr, M.rowid, ComplexF64.(M.elval))
end

# fermion sign of c_o / c^dag_o on a bit configuration under ordering convention `conv`
#   :asc  state = c^dag_{o1} c^dag_{o2} ... |0>, o1 < o2 < ...
#   :desc state = c^dag_{ok} ... c^dag_{o1} |0>
before(conf, o, conv) = conv === :asc ? count_ones(conf & ((1 << (o - 1)) - 1)) : count_ones(conf >> o)
function annihilate(conf, o, conv)
    (conf >> (o - 1)) & 1 == 1 || return (0, conf)
    ((-1)^before(conf, o, conv), conf & ~(1 << (o - 1)))
end

"""Signed permutation P: basis(ne) -> basis(no-ne) for phases eta and convention conv."""
function ph_matrix(bs, bsf, eta, conv)
    idx = Dict(c => i for (i, c) in enumerate(bsf.cfs.conf))
    I = Int[]; J = Int[]; V = ComplexF64[]
    full = (1 << no) - 1
    for (j, conf) in enumerate(bs.cfs.conf)
        occ = [o for o in 1:no if (conf >> (o - 1)) & 1 == 1]
        # P c^dag_{o1}..c^dag_{ok}|0> = prod eta * c_{obar1} .. c_{obark} |full>   (asc)
        ops = conv === :asc ? occ : reverse(occ)
        c = full; sg = ComplexF64(1)
        for o in reverse(ops)                     # rightmost operator acts first
            f, c = annihilate(c, partner[o], conv); sg *= f * eta[o]
        end
        push!(I, idx[c]); push!(J, j); push!(V, sg)
    end
    sparse(I, J, V, bsf.dim, bs.dim)
end

inner(A, B) = sum(conj.(A) .* B)          # Frobenius inner product of sparse matrices
"""Least-squares X ~ lam*Y + c*P (sparse); returns (lam, c, relative residual)."""
function fit(X, Y, P)
    nx = norm(X); nx == 0 && norm(Y) == 0 && return (NaN, 0.0, 0.0)
    G = [inner(Y, Y) inner(Y, P); inner(P, Y) inner(P, P)]; h = [inner(Y, X), inner(P, X)]
    coef = pinv(G) * h
    (coef[1], coef[2], norm(X - coef[1] * Y - coef[2] * P) / max(nx, 1e-300))
end
fit0(X, Y) = (lam = inner(Y, X) / inner(Y, Y); (lam, norm(X - lam * Y) / max(norm(X), 1e-300)))

# 1. ordering convention from FuzzifiED's own c_a c_b matrix elements
function convention()
    ne = N; bs = basis(ne); bs2 = basis(ne - 2)
    a, b = 1, no
    M = spmat(bs, bs2, Terms(1.0, [0, a, 0, b]))
    for conv in (:asc, :desc)
        ok = true
        for (j, conf) in enumerate(bs.cfs.conf)
            f1, c1 = annihilate(conf, b, conv); f1 == 0 && continue
            f2, c2 = annihilate(c1, a, conv); f2 == 0 && continue
            i = findfirst(==(c2), bs2.cfs.conf)
            ok &= abs(M[i, j] - f1 * f2) < 1e-12
        end
        ok && return conv
    end
    error("no ordering convention reproduces FuzzifiED's pairing matrix elements")
end
const CONV = convention()
println("N=$N  ordering convention = $CONV")

# 2. phase candidates: eta_o = phm(m) * phf(f)
m_of(o) = lz2[o] / 2
cands = Dict(
    "1"                => [1.0 + 0im for o in 1:no],
    "(-1)^(s-m)"       => [ComplexF64((-1)^round(Int, s - m_of(o))) for o in 1:no],
    "eps_f"            => [ComplexF64(fl[o] > 0 ? 1 : -1) for o in 1:no],
    "(-1)^(s-m)*eps_f" => [ComplexF64((-1)^round(Int, s - m_of(o)) * (fl[o] > 0 ? 1 : -1)) for o in 1:no])
lzt, lpt = P0.tms_lzlp_pt; c2t = P0.tms_c2
covariance = Dict{String,Float64}()
for (nm, eta) in cands
    worst = 0.0
    for ne in 0:N
        b1 = basis(ne); b2 = basis(no - ne); P = ph_matrix(b1, b2, eta, CONV)
        for t in (lzt, c2t)
            worst = max(worst, norm(P * spmat(b1, b1, t) - spmat(b2, b2, t) * P))
        end
        worst = max(worst, norm(P * spmat(b1, b1, lpt) - spmat(b2, b2, lpt) * P))
    end
    covariance[nm] = worst
    @printf("phase %-18s  max ||P A - A P|| over Lz, L+, C2 = %.2e\n", nm, worst)
end
# prefer the strictly covariant map (P S P^-1 = S); "(-1)^(s-m)" alone rotates the flavour spin by pi about z
best = covariance["(-1)^(s-m)*eps_f"] < 1e-10 ? "(-1)^(s-m)*eps_f" : argmin(covariance); eta = cands[best]
covariance[best] < 1e-10 || error("no covariant phase among candidates")
println("covariant phase: $best")

# 3. single-segment interactions and modes
den(M) = GetDensityMod(N, 2, M); pair = GetPairingMod(N, 2, [0 1; 0 0])
dens = [("n[I]", den([1 0; 0 1])), ("n[sz]", den([1 0; 0 -1])), ("n[s+]", den([0 1; 0 0]))]
hseg = [("DenInt", GetDenIntTerms(N, 2)), ("PairInt", GetPairIntTerms(N, 2, [0 1; 0 0])),
        ("C2seg", GetC2Terms(N, 2, :SU) + 0.5 * GetPolTerms(N, 2))]
report = Dict{String,Any}()
for ne in 0:N
    b1 = basis(ne); b2 = basis(no - ne); P = ph_matrix(b1, b2, eta, CONV)
    for (nm, t) in hseg
        X = P * spmat(b1, b1, t); Y = spmat(b2, b2, t) * P
        lam, c, r = fit(X, Y, P)
        report["$nm ne=$ne"] = (r, lam, c)
    end
    for (nm, amd) in dens, l in 0:N-1
        t = GetComponent(amd, l, 0); isempty(t) && continue
        tt = SimplifyTerms(t); isempty(tt) && continue
        X = P * spmat(b1, b1, tt); best_ = (Inf, "", 0.0, 0.0)
        for (nm2, amd2) in dens
            t2 = SimplifyTerms(GetComponent(amd2, l, 0)); isempty(t2) && continue
            lam, c, r = fit(X, spmat(b2, b2, t2) * P, P)
            r < best_[1] && (best_ = (r, nm2, lam, c))
        end
        report["$nm l=$l ne=$ne"] = best_          # (residual, matched mode, lambda, const)
    end
    if ne >= 2
        b0 = basis(ne - 2); b3 = basis(no - ne + 2); P0m = ph_matrix(b0, b3, eta, CONV)
        for l in 0:N-1
            t = SimplifyTerms(GetComponent(pair, l, 0)); isempty(t) && continue
            td = SimplifyTerms(GetComponent(pair', l, 0)); isempty(td) && continue
            X = P0m * spmat(b1, b0, t)           # ne -> no-ne+2
            Y = spmat(b2, b3, td) * P            # ne -> no-ne -> no-ne+2
            lam, r = fit0(X, Y); report["Delta l=$l ne=$ne"] = (r, lam)
        end
    end
end
for k in sort(collect(keys(report)))
    println(rpad(k, 26), " ", report[k])
end
worst = maximum(real(first(v)) for v in values(report))   # every entry starts with its residual
@printf("PH_CHECK N=%d worst relative residual %.2e %s\n", N, worst, worst < 1e-10 ? "PASS" : "FAIL")
