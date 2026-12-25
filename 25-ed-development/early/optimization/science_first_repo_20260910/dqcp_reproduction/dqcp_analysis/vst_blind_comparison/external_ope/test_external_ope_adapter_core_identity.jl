#!/usr/bin/env julia
# Smoke shared cache-core type identity in the generic-worker load context.
#
# Each adapter is evaluated in a fresh Julia process because it deliberately
# exports the same Main.load_external_ope_adapter entry point. This loads only
# source definitions: neither invocation supplies a manifest or reads a cache.
using Test

const HERE = @__DIR__
const WORKER = joinpath(HERE, "external_ope_cache_worker.jl")

function worker_context_type_smoke(adapter, module_name)
    project_dir = dirname(Base.active_project())
    source = """
        include($(repr(WORKER)))
        include($(repr(joinpath(HERE, adapter))))
        adapter_module = getfield(Main, Symbol($(repr(module_name))))
        @assert getfield(adapter_module, :CacheContract) === Main.ExternalOPECacheCore.CacheContract
        @assert getfield(adapter_module, :ProjectedLeg) === Main.ExternalOPECacheCore.ProjectedLeg
        @assert isdefined(Main, :load_external_ope_adapter)
        """
    run(`$(Base.julia_cmd()) --project=$project_dir --startup-file=no -e $source`)
end

@testset "worker and adapters share ExternalOPECacheCore types" begin
    worker_context_type_smoke("n6_n9_cached_scientific_adapter.jl", "N6N9CachedScientificAdapter")
    worker_context_type_smoke("n10_cached_fg_scientific_adapter.jl", "N10CachedFGScientificAdapter")
end
