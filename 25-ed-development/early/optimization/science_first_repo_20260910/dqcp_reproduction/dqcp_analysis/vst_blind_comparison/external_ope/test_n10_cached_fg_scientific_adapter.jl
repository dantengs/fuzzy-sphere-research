#!/usr/bin/env julia
# Julia source smoke: parse the deployed adapter and microscopic definitions.
#
# Run on cluster-example after `module load julia/1.11.7`; this intentionally parses
# only, so it does not deserialize caches, create outputs, or load bootstrap
# data. The separate `--inspect` integration command performs hash-bound cache
# reads when the deployment control root is available.
using Test

const HERE = @__DIR__
const ADAPTER = joinpath(HERE, "n10_cached_fg_scientific_adapter.jl")
const MICRO = joinpath(HERE, "n10_microscopic_operators.jl")

@testset "N10 cache adapter Julia source smoke" begin
    for path in (ADAPTER, MICRO)
        text = read(path, String)
        @test Meta.parse("begin\n" * text * "\nend") isa Expr
    end
    text = read(ADAPTER, String)
    @test occursin("FULL_K2_MODES_SHA256", text)
    @test occursin("n10_vector_and_tensor_observables", text)
    @test occursin("retain_indices", text)
    @test !occursin("read_bootstrap", lowercase(text))
end
