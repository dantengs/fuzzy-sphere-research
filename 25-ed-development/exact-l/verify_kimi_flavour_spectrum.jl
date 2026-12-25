# Independent check of the kimi-branch flavour-HW compression:
#   1. is the Hamiltonian really an SO(5) flavour scalar ([C2, T_i] = 0)?
#   2. does the compressed spectrum equal the C2 = casimir sub-spectrum
#      extracted from the *full* sector ED (same count, same values)?
# Read-only: touches no repository state.

include(raw"X:\research\fuzzy-sphere-physics-core-kimi\scripts\load.jl")
using O5Vector, FuzzySphereCore, LinearAlgebra, SparseArrays

BLAS.set_num_threads(1)
const THETA = (U1 = 0.197, h1 = -0.0985)

function report(N; q1 = 0, q2 = 0, parity = 0, casimir = 0.0, label = "")
    full = O5Vector.prepare_exact_l(N; L = 0, M = 0, q1, q2, parity)
    coeffs = full.family.coefficients(THETA)
    H = sum(a * T for (a, T) in zip(coeffs, full.family.terms))
    C2 = full.observables.C2

    # --- symmetry: each affine term must commute with the flavour Casimir
    comm = [norm(C2 * T - T * C2) / max(norm(C2) * norm(T), eps()) for T in full.family.terms]

    F = eigen(Hermitian(Matrix(H)))
    evf = real.(F.values)
    c2f = [real(v' * (C2 * v)) for v in eachcol(F.vectors)]
    sel = findall(e -> abs(e - casimir) < 1e-8, c2f)

    comp = O5Vector.prepare_flavour_hw(N; L = 0, M = 0, q1, q2, parity, casimir)
    Hc = sum(a * T for (a, T) in zip(coeffs, comp.family.terms))
    evc = real.(eigvals(Hermitian(Matrix(Hc))))

    match = isempty(sel) ? NaN :
            maximum(abs.(sort(evc) .- sort(evf[sel])))
    contain = isempty(evc) ? NaN : maximum(minimum(abs.(evf .- e)) for e in evc)

    println("== N=$N $label (q1=$q1,q2=$q2,p=$parity) casimir=$casimir")
    println("   full dim=$(length(evf))   compressed dim=$(length(evc))   #(full states with C2=casimir)=$(length(sel))")
    println("   rel ||[C2,T]|| for (density,gradient,field) = ", round.(comm, sigdigits = 3))
    println("   max|compressed - matching full C2-subspectrum| = ", match)
    println("   max|compressed - nearest full eigenvalue|      = ", contain)
    k = min(5, length(evc))
    println("   lowest compressed      = ", round.(sort(evc)[1:k], digits = 9))
    println("   lowest full (5)        = ", round.(evf[1:min(5, end)], digits = 9))
    println("   ...their C2 labels     = ", round.(c2f[1:min(5, end)], digits = 6))
    println("   lowest full C2=casimir = ",
            round.(sort(evf[sel])[1:min(k, length(sel))], digits = 9))
    println()
    nothing
end

for N in (4, 6, 7)
    report(N; q1 = 0, q2 = 0, parity = 0, casimir = 0.0, label = "neutral L=0 / flavour singlet")
    report(N; q1 = 1, q2 = 0, parity = 1, casimir = 2.0, label = "charged L=0 / flavour vector")
end
