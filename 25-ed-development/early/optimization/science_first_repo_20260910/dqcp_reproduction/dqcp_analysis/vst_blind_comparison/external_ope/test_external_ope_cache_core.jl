using Test
using LinearAlgebra

include(joinpath(@__DIR__, "external_ope_cache_core.jl"))
using .ExternalOPECacheCore

function leg(id, states, coeffs)
    projected_leg(id, "zero", ["raw$(i)" for i in eachindex(states)], states, coeffs,
        "cachehash", "basishash"; k2=0.0, energy=1.0, energy_variance=0.0)
end

@testset "complex K-dagger-K reconstruction" begin
    raw = [ComplexF64[1,0], ComplexF64[0,1]]
    p = leg("S", raw, ComplexF64[inv(sqrt(2)), im*inv(sqrt(2))])
    @test p.state ≈ ComplexF64[inv(sqrt(2)), im*inv(sqrt(2))]
    @test_throws ErrorException projected_leg("bad", "zero", ["a","b"], raw,
        ComplexF64[1, 1], "h", "b"; k2=0, energy=0, energy_variance=0)
    @test contract_projected(identity, p, p) ≈ 1
end

@testset "stress-null S isolation is rescaling/order invariant" begin
    response = CandidateResponse(["rho2","pair2"], ComplexF64[2, 1], ComplexF64[1, 3], [sqrt(5), sqrt(10)], 1+0im, 0.0)
    isolated = isolate_primary_singlet(response)
    @test isolated.status == "PASS"
    @test isolated.stress_residual ≤ 1e-8
    @test isolated.singlet_overlap ≈ 1
    scaled = CandidateResponse(["rho2","pair2"], ComplexF64[14, 0.5], ComplexF64[7, 1.5], [7sqrt(5), 0.5sqrt(10)], 1+0im, 0.0)
    isolated_scaled = isolate_primary_singlet(scaled)
    @test isolated.normalized_condition ≈ isolated_scaled.normalized_condition atol=1e-12
    singular = CandidateResponse(["a","b"], ComplexF64[1,2], ComplexF64[2,4], [1,1], 1+0im, 0.0)
    @test_throws ErrorException isolate_primary_singlet(singular)
    bad_phase = CandidateResponse(["a","b"], ComplexF64[1,im], ComplexF64[2,3], [1,1], 1+0im, 0.0)
    @test_throws ErrorException isolate_primary_singlet(bad_phase)
end

@testset "SO5 tensor CG dual convention" begin
    basis = stt_cartesian_basis()
    @test length(basis) == 14
    gram = [tr(a*b) for a in basis, b in basis]
    @test gram ≈ Matrix{Float64}(I,14,14) atol=1e-14
    q = [trace_cg(a,b,c) for a in basis,b in basis,c in basis]
    contraction = [sum(q[a,b,c]*q[a,b,d] for a in 1:14,b in 1:14) for c in 1:14,d in 1:14]
    @test contraction ≈ (27/20) * Matrix{Float64}(I,14,14) atol=3e-14
    @test isometric_cg(basis[1],basis[2],basis[3]) ≈ sqrt(20/27)*trace_cg(basis[1],basis[2],basis[3])
    result = ttt_conventions(6.0 + 0im, 2.0, 3.0)
    @test result.trace ≈ 1
    @test result.isometric ≈ sqrt(27/20)
end

@testset "forbidden controls and centered diagonals" begin
    raw = [ComplexF64[1,0], ComplexF64[0,1]]
    vacuum = leg("0", raw, ComplexF64[1,0])
    s = leg("S", raw, ComplexF64[0,1])
    diagonal = x -> [2x[1], 3x[2]]
    @test centered_diagonal(diagonal, s, vacuum) ≈ 1
    @test normalized_forbidden_ok(1e-11 + 0im, 1e-12)
    @test !normalized_forbidden_ok(1e-4 + 0im, 1e-12)
end
