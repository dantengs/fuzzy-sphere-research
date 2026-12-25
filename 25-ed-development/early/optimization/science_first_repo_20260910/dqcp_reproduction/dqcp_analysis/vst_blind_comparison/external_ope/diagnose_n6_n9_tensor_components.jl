#!/usr/bin/env julia

include(joinpath(@__DIR__, "external_ope_cache_core.jl"))
include(joinpath(@__DIR__, "n6_n9_cached_scientific_adapter.jl"))

module N6N9TensorComponentDiagnostic

using TOML, LinearAlgebra
using ..ExternalOPECacheCore
const A = Main.N6N9CachedScientificAdapter

function amplitude(actions, roles, observable)
    terms = A.SimplifyTerms(A.GetComponent(observable, 0.0, 0.0))
    op = A.Operator(actions.b0, actions.bg, terms; red_q=0)
    dot(roles["T_G"].state, op * roles["vacuum"].state)
end

function main(path)
    m = TOML.parsefile(path)
    nm = Int(m["nm"])
    caches = Dict(String(x["id"]) => A.cache(x, nm) for x in m["cache_provenance"])
    roles = Dict(name => A.role(name, m["state_roles"][name], caches, nm)
        for name in ("vacuum", "S", "stress", "T_G", "T_F", "V"))
    factory = String(m["action_factory_path"])
    Base.include(A, factory)
    actions = Base.invokelatest(A.n6n9_actions, m, caches, roles)
    density = [A.GetDensityObs(nm, A.NF_DQCP, matrix) for matrix in A.SO5_GAMMAS]

    existing = Base.invokelatest(A.n6n9_vector_and_tensor_observables, nm).tensor_g
    println("existing_tensor_g|", amplitude(actions, roles, existing))
    gterms = A.SimplifyTerms(A.GetComponent(existing, 0.0, 0.0))
    gzero = A.Operator(actions.b0, gterms)
    gstate = gzero * roles["vacuum"].state
    for level in caches["zero_pair01"].payload.levels
        if level.ell == 0 && abs(level.c2 - 5) <= 1e-8
            println("pair01_tensor|raw=", level.state_index, "|energy=", level.energy,
                "|c2=", level.c2, "|overlap=", dot(ComplexF64.(level.state), gstate))
        end
    end
    for i in 1:5
        observable = A.StoreComps(density[i]' * density[i])
        println("Q", i, i, "|", amplitude(actions, roles, observable))
    end
    for i in 1:4, j in (i + 1):5
        observable = A.StoreComps((density[i]' * density[j] + density[j]' * density[i]) / 2)
        println("Q", i, j, "|", amplitude(actions, roles, observable))
    end
end

end

length(ARGS) == 1 || error("usage: diagnose_n6_n9_tensor_components.jl MANIFEST.toml")
N6N9TensorComponentDiagnostic.main(ARGS[1])
