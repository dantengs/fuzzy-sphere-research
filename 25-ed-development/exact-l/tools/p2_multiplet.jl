# P2: SO(5) multiplet structure across flavour weights.
#
# An irrep appears in a weight sector iff its weight diagram contains that
# weight, at one and the same energy. The vector (1,0) contains both the zero
# weight and the highest weight, so the C2=2 spectrum of the neutral sector
# must contain the C2=2 spectrum of the charged (q1=1) sector as a multiset;
# likewise for (2,0) at C2=5. The trivial rep has no (1,0) weight, so the
# charged C2=0 channel must be empty.
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, FuzzySphereCore, LinearAlgebra, Printf

const THETA = (U1 = 0.197, h1 = -0.0985)

function channel_spectrum(N, L, q1, parity, casimir; context = O5Vector.ExactLContext(N))
    p = O5Vector.prepare_flavour_hw(N; L = L, M = 0, q1 = q1, q2 = 0,
                                    parity = parity, casimir = casimir, context = context)
    n = size(p.W, 2)
    n == 0 && return Float64[]
    s = lowest_states(at(p.family, THETA); nev = n, method = :dense, tol = 1e-10)
    sort(s.E)
end

function containment(big, small; atol = 1e-9)
    remaining = copy(big)
    matched = 0
    worst = 0.0
    for e in small
        isempty(remaining) && break
        i = argmin(abs.(remaining .- e))
        if abs(remaining[i] - e) < atol
            worst = max(worst, abs(remaining[i] - e))
            deleteat!(remaining, i)
            matched += 1
        end
    end
    (matched, worst)
end

# The flavour parity (parity of n1+...+n5) is an SO(5) singlet label, so a
# multiplet lives entirely in one parity sector. The charged sector uses
# parity=1, hence its zero-weight partners sit in the *neutral parity=1*
# sector - comparing against neutral parity=0 (as a first pass did) must give
# zero overlap even though the machinery is correct.
for N in (6, 7)
    ctx = O5Vector.ExactLContext(N)
    println("== N=$N")
    for casimir in (2.0, 5.0)
        charged = channel_spectrum(N, 0, 1, 1, casimir; context = ctx)
        for neutral_parity in (1, 0)
            neutral = channel_spectrum(N, 0, 0, neutral_parity, casimir; context = ctx)
            matched, worst = containment(neutral, charged)
            @printf("   C2=%.0f : neutral(p=%d) %3d, charged(p=1) %3d, matched %3d/%3d (worst |dE|=%.2e)\n",
                    casimir, neutral_parity, length(neutral), length(charged),
                    matched, length(charged), worst)
        end
        neutral1 = channel_spectrum(N, 0, 0, 1, casimir; context = ctx)
        @printf("        charged  first: %s\n", string(round.(charged[1:min(5, end)], digits = 9)))
        @printf("        neutral1 first: %s\n", string(round.(neutral1[1:min(5, end)], digits = 9)))
    end
end
