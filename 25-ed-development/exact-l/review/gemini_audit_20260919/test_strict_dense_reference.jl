using LinearAlgebra, Test
include("strict_dense_reference.jl")
using .StrictDenseReference
@testset "small dense oracle" begin
    s = strict_dense_reference(Diagonal([3.,1.,2.]),Diagonal([0.,2.,0.]);nev=2)
    @test s.values ≈ [2.,3.]
    @test s.target_dimension == 2
    @test maximum(s.casimir_residuals) == 0
    @test_throws ErrorException strict_dense_reference(Diagonal([3.,1.,2.]),Diagonal([0.,2.,0.]);nev=3)
    @test_throws ErrorException strict_dense_reference([0. 1.;1. 0.],Diagonal([0.,2.]))
    @test_throws ErrorException strict_dense_reference(zeros(2,2),Diagonal([0.,4.]);target_casimir=2.)
    @test_throws ArgumentError strict_dense_reference(zeros(3,3),zeros(3,3);max_dimension=2)
    H=ComplexF64[0 im;-im 0]
    s = strict_dense_reference(H,zeros(ComplexF64,2,2))
    @test s.values ≈ [-1.,1.]
    @test maximum(s.h_residuals) < 1e-12
    @test norm(s.vectors'*s.vectors-I)<1e-12
    @test_throws ErrorException strict_dense_reference([0. 1.;0. 0.],zeros(2,2))
end
