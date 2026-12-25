# B2: model-term and KK-generator term construction time, original vs batched SimplifyTerms.
# usage: julia --threads=T b2_terms.jl N fast(0/1) out.toml
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, TOML, SHA
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); fast = ARGS[2] == "1"; out = ARGS[3]
fast && enable_fast_simplify!()
function canon(cpd)   # numeric fingerprint: sum over channels/components of coeff * w(term)
    w(c) = (h = bytes2hex(sha256(reinterpret(UInt8, Vector{Int64}(c)))); parse(Int, h[1:8]; base=16) / 0xffffffff)
    acc = ComplexF64(0)
    for (k, c) in enumerate(cpd), p in 1:2
        a = c.amd[p]; ll = c.ch[1, p]
        acc += c.coeff * k
        a === :Identity && continue
        for m2 in -ll:2:ll, t in GetComponent(a, ll / 2, m2 / 2)
            acc += c.coeff * t.coeff * w(t.cstr) * (1 + 0.1m2)
        end
    end
    [real(acc), imag(acc)]
end
res = Dict{String,Any}("N"=>N, "fast"=>fast, "threads"=>Threads.nthreads())
for rep in 1:2
    t = time(); tpl = hamiltonian_template(N); res["terms_s_$rep"] = time() - t
    t = time(); c = Tcc.ZhouGenerator.generator_candidates(N); res["kk_terms_s_$rep"] = time() - t
    if rep == 2
        res["digest_H"] = canon(tpl.template); res["digest_C2"] = canon(tpl.c2)
        res["digest_KKd"] = canon(c.density_squared); res["digest_KKp"] = canon(c.symplectic_pair_squared)
    end
end
open(io -> TOML.print(io, res; sorted=true), out, "w"); println(res)
