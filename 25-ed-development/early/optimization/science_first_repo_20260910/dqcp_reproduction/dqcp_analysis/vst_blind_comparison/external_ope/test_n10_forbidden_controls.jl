#!/usr/bin/env julia
# No-cache-I/O runtime test for the N10 structural forbidden controls.
using Test
using LinearAlgebra

const HERE = @__DIR__
include(joinpath(HERE, "n10_cached_fg_scientific_adapter.jl"))
const Adapter = N10CachedFGScientificAdapter

function retained_source(indices, residual)
    (payload=(levels=Dict(i => (h_residual=residual,) for i in indices),),)
end

@testset "N10 odd-V forbidden controls are structural" begin
    source_zero = retained_source((1,3,4,15,20,22,25), 2e-9)
    source_tg = retained_source((1,4,6), 3e-9)
    inspected = (zero=Dict("zero_0_S_stress" => source_zero, "T_G" => source_tg),)
    actions = (gforward=Matrix{ComplexF64}(I, 2, 2),
        g0=ComplexF64[2 0; 0 3], term_hashes=Dict("V" => "v_hash", "G" => "g_hash"))
    legs = Dict("vacuum" => (state=ComplexF64[1,0],), "T_G" => (state=ComplexF64[1,0],),
        "S" => (state=ComplexF64[0,1],))
    rows = Adapter.measured_forbidden_controls(actions, legs, inspected)
    by_id = Dict(row.id => row for row in rows)
    for id in ("lambda_VVV", "lambda_VSS", "lambda_VST", "lambda_VTT")
        @test by_id[id].value == 0.0 + 0im
        @test by_id[id].normalized_solver_residual == 0.0
        @test occursin("exact particle-hole parity", by_id[id].operator_map)
    end
    @test by_id["lambda_SST"].value == 3.0 + 0im
    @test by_id["lambda_SST"].normalized_solver_residual == 3e-9
    @test by_id["lambda_SST"].operator_term_hash == "g_hash"
end
