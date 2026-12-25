# v0.0.3: zero-weight technique.  Every O(5) irrep built from vectors has the zero weight (the B2
# root lattice is Z^2), and the zero-weight space of R carries a representation of the Weyl group
# D4 = <Y1, Y2, X>.  The targets of this project sit in one-dimensional pieces of it:
#     phi (vector, p=1):  v0 direction            -> neutral p=1, (Y1,Y2,X) = (+,+,+), once
#     T2  (14, p=0):      e5e5 - delta/5          -> neutral p=0, (+,+,+), once (the other, X-odd)
#     J   (10, p=0):      x1^x2 (Y1=-,Y2=+)       -> neutral p=0, (Y1,Y2) = (-,+), once
# so all of them can be solved in neutral blocks with the full D4 reduction.  Filters (G3):
#     phi: one-sided  lambda (C2 - 2)   (pseudo-singlets, C2 = 0, are det-type: Y = -1, not in sector)
#     J:   one-sided  lambda (C2 - 3)   (no C2 < 3 irrep has a (-,+) zero-weight vector)
#     T2:  two-sided  lambda (C2 - 5)^2 (true singlets, C2 = 0, share the (+,+,+) sector)
# OPE: with zero-weight states the vector insertion is the zero component
#     O0 = sum_m (c+_{m,v0} c_{m,s0} + h.c.) / (n sqrt(4 pi)),
# which lives entirely on segment C (single-segment, rank 0, flips the v-parity).  With O+ and O0
# unit-normalised components of the same vector operator, the SO(5) Wigner-Eckart theorem gives
#     <phi0|O0|S>/<phi0|O0|0> = <phi+|O+|S>/<phi+|O+|0>                       (singlet -> vector)
#     <T2_0|O0|phi0>/<phi0|O0|0> = (2/sqrt5) <T2+|O+|phi+>/<phi+|O+|0>       (CG of v0 v0 -> t)
# both checked numerically in test_zeroweight.jl.

"""O0 = normalization * sum_m (c†_{v0} c_{s0} + c†_{s0} c_{v0}) on segment C."""
function build_vector_zero(n::Int; normalization::Real=1 / (n * sqrt(4pi)))
    local_terms = normalization * GetPolTerms(n, 2, [0.0 1.0; 1.0 0.0])
    cpd = SingleSegCouple(3, 3, local_terms, Int64[0, 0, 0, 0, 1])
    m0 = zeros(Float64, 6, 6); m0[5, 6] = 1; m0[6, 5] = 1
    full = normalization * GetPolTerms(n, 6, m0)
    err = O5Observables222.Model.coefficient_error(O5Observables222.Model.expand_couplings(cpd), full)
    err < 2e-11 || error("O0 reconstruction failed: $err")
    (couplings=cpd, full_terms=full, reconstruction=err)
end

"""Rectangular prepared action source -> target (o5_v0.0.6 path: vendor seg ops, cached 9j, prepared)."""
function cc_transition(source_seg, source_space, target_seg, target_space, cpd; workers=Threads.nthreads())
    sgop = BuildSegOperators(source_seg.spaces, target_seg.spaces, cpd; ident_seg=[1, 2, 3],
                             num_th=FuzzifiED.NumThreads, disp_std=false)
    op, _ = build_cached_rectangular(source_space, target_space, cpd, sgop; num_th=1)
    p = prepare_action(op)
    workers == 1 ? p : thread_action(p; workers)
end

"""x -> H x + lambda (C - c)^2 x  (two-sided filter, two C2 applications)."""
struct Penalty2Action{A,B}
    H::A
    C::B
    lambda::Float64
    c::Float64
    t1::Vector{Float64}
    t2::Vector{Float64}
end
Penalty2Action(H, C, lambda, c) = Penalty2Action(H, C, Float64(lambda), Float64(c), zeros(size(H, 1)), zeros(size(H, 1)))
Base.size(a::Penalty2Action) = size(a.H); Base.size(a::Penalty2Action, k::Int) = size(a.H, k)
Base.eltype(::Penalty2Action) = Float64
function LinearAlgebra.mul!(y::AbstractVector{Float64}, a::Penalty2Action, x::AbstractVector{Float64})
    mul!(a.t1, a.C, x); @. a.t1 -= a.c * x          # (C - c) x
    mul!(a.t2, a.C, a.t1); @. a.t2 -= a.c * a.t1    # (C - c)^2 x
    mul!(y, a.H, x); @. y += a.lambda * a.t2
    y
end
(a::Penalty2Action)(x::AbstractVector) = mul!(similar(x), a, x)

"""Zero-weight placement of a target: (L, p, y1, y2, use X+, C2, two_sided)."""
function zw_target(name::AbstractString, L::Int)
    name == "phi" && return (L=L, p=1, y1=1, y2=1, X=true, c=2.0, two_sided=false)
    name == "T2" && return (L=L, p=0, y1=1, y2=1, X=true, c=5.0, two_sided=true)
    name == "J" && return (L=L, p=0, y1=-1, y2=1, X=false, c=3.0, two_sided=false)
    error("no zero-weight placement for $name")
end
