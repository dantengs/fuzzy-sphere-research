const ROOT = normpath(joinpath(@__DIR__, ".."))
const ORIGINAL_ROOT = get(ENV, "ZHOU_ORIGINAL_ROOT", normpath(joinpath(ROOT, "..", "..", "..", "Zhou_v0.0.1")))
const ORIGINAL = joinpath(ORIGINAL_ROOT, "upstream", "FuzzifiED.jl", "src", "core", "term.jl")
const PATCHED = joinpath(ROOT, "overrides", "core", "term.jl")

module OriginalTerms
    include(Main.ORIGINAL)
end
module PatchedTerms
    include(Main.PATCHED)
end

function input_data(n)
    state = UInt64(1234)
    nextint(k) = begin
        state = state * UInt64(6364136223846793005) + UInt64(1)
        Int((state >> 32) % UInt64(k))
    end
    [(ComplexF64((nextint(9) - 4) / 8, (nextint(9) - 4) / 8),
      Int64[nextint(2), nextint(8) + 1,
            nextint(2), nextint(8) + 1,
            nextint(2), nextint(8) + 1,
            nextint(2), nextint(8) + 1]) for _ in 1:n]
end

function terms_for(mod, raw)
    T = getfield(mod, :Term)
    T[T(c, copy(s)) for (c, s) in raw]
end

function coeff_map(tms)
    Dict(Tuple(tm.cstr) => tm.coeff for tm in tms)
end

# These loops mirror the nonzero input patterns of GetDenIntTerms,
# GetPairIntTerms, and GetC2Terms(:SU) at the N=10, two-flavour segment.
# Dyadic stand-in matrix elements test the term algebra without loading
# Wigner-symbol dependencies.
function dqcp_raw_inputs(nm=10, nf=2)
    den = Tuple{ComplexF64, Vector{Int64}}[]
    pair = Tuple{ComplexF64, Vector{Int64}}[]
    casimir = Tuple{ComplexF64, Vector{Int64}}[]
    for o1 in 1:(nm * nf), o2 in 1:(nm * nf), o3 in 1:(nm * nf)
        o1 == o2 && continue
        m1, f1 = divrem(o1 - 1, nf) .+ (1, 1)
        m2, f2 = divrem(o2 - 1, nf) .+ (1, 1)
        m3, f3 = divrem(o3 - 1, nf) .+ (1, 1)
        m4 = m1 + m2 - m3
        1 <= m4 <= nm || continue
        coeff = ComplexF64((mod(m1 + 2m2 + 3m3, 7) + 1) / 16)
        if f2 == f3
            o4 = (m4 - 1) * nf + f1
            o3 == o4 || push!(den, (coeff, Int64[1, o1, 1, o2, 0, o3, 0, o4]))
        end
        if f1 == 1 && f2 == 2 && f3 == 2
            o4 = (m4 - 1) * nf + 1
            o3 == o4 || push!(pair, (coeff, Int64[1, o1, 1, o2, 0, o3, 0, o4]))
        end
    end
    for m1 in 1:nm, m2 in 1:nm, f1 in 1:nf, f2 in 1:nf
        o1 = f1 + nf * (m1 - 1)
        o2 = f2 + nf * (m1 - 1)
        o3 = f2 + nf * (m2 - 1)
        o4 = f1 + nf * (m2 - 1)
        push!(casimir, (ComplexF64(1 / 2), Int64[1, o1, 0, o2, 1, o3, 0, o4]))
        push!(casimir, (ComplexF64(-1 / (2nf)), Int64[1, o1, 0, o1, 1, o3, 0, o3]))
    end
    return (den=den, pair=pair, casimir=casimir)
end

function test_equivalence()
    for n in (0, 1, 127, 16_383, 16_384, 40_000)
        raw = input_data(n)
        old = OriginalTerms.SimplifyTerms(terms_for(OriginalTerms, raw))
        new = PatchedTerms.SimplifyTerms(terms_for(PatchedTerms, raw))
        @assert coeff_map(old) == coeff_map(new) "coefficient mismatch at n=$n"
        @assert [(tm.cstr, tm.coeff) for tm in new] ==
                [(tm.cstr, tm.coeff) for tm in PatchedTerms.SimplifyTerms(terms_for(PatchedTerms, raw))]
    end
    raw = [(1.0 + 0.0im, Int64[0, 2, 1, 2]),
           (-1.0 + 0.0im, Int64[0, 2, 1, 2])]
    @assert isempty(PatchedTerms.SimplifyTerms(terms_for(PatchedTerms, raw)))
    tiny = [(1.0e-15 + 0.0im, Int64[1, 1, 0, 1])]
    @assert isempty(PatchedTerms.SimplifyTerms(terms_for(PatchedTerms, tiny)))
    @assert length(PatchedTerms.SimplifyTerms(terms_for(PatchedTerms, tiny); cutoff=0.0)) == 1
    physical = dqcp_raw_inputs()
    for (name, raw) in pairs(physical)
        old = OriginalTerms.SimplifyTerms(terms_for(OriginalTerms, raw))
        new = PatchedTerms.SimplifyTerms(terms_for(PatchedTerms, raw))
        @assert coeff_map(old) == coeff_map(new) "N=10 $name coefficient mismatch"
        println("N10 ", name, " raw=", length(raw), " unique=", length(new))
    end
    println("equivalence passed, threads=", Threads.nthreads())
end

test_equivalence()

if get(ENV, "ZHOU_BENCH", "0") == "1"
    function measure(f, x)
        samples = [@timed f(x) for _ in 1:11]
        times = sort([s.time for s in samples])
        bytes = sort([s.bytes for s in samples])
        return times[6], bytes[6]
    end
    physical = dqcp_raw_inputs()
    for (name, raw) in pairs((den=physical.den, pair=physical.pair,
                              casimir=physical.casimir, synthetic_80k=input_data(80_000)))
        old = terms_for(OriginalTerms, raw)
        new = terms_for(PatchedTerms, raw)
        OriginalTerms.SimplifyTerms(old)
        PatchedTerms.SimplifyTerms(new)
        GC.gc()
        a = measure(OriginalTerms.SimplifyTerms, old)
        GC.gc()
        b = measure(PatchedTerms.SimplifyTerms, new)
        println("threads=", Threads.nthreads(), " case=", name, " n=", length(raw),
                " original_s=", a[1], " patched_s=", b[1],
                " original_bytes=", a[2], " patched_bytes=", b[2])
    end
end
