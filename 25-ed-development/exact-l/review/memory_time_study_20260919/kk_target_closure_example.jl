using LinearAlgebra, Test
include(raw"X:/research/fuzzy sphere计算优化/kimi-ds-gemini/packages/FuzzySphereCore/src/conformal.jl")
source_E = [2.0,4.0]
target_E = [1.0,3.0,5.0]
Lambda = [1.0 0.0; 0.0 1.0; 2.0 3.0]
Kfull = lowering_matrix(Lambda,target_E,source_E)
Kmissing = lowering_matrix(Lambda[1:1,:],target_E[1:1],source_E)
closed = findall(<(maximum(source_E)-1e-10),target_E)
Kclosed = lowering_matrix(Lambda[closed,:],target_E[closed],source_E)
Gfull = Matrix(k2_operator([Kfull];weights=[1.0]))
Gmissing = Matrix(k2_operator([Kmissing];weights=[1.0]))
Gclosed = Matrix(k2_operator([Kclosed];weights=[1.0]))
@testset "KK target energy closure" begin
    @test Kfull == [1.0 0.0;0.0 1.0;0.0 0.0]
    @test closed == [1,2]
    @test Gclosed == Gfull
    @test eigvals(Hermitian(Gmissing)) == [0.0,1.0]
    @test eigvals(Hermitian(Gfull)) == [1.0,1.0]
    @test Gfull-Gmissing == [0.0 0.0;0.0 1.0]
    @test Lambda[3,:] != zeros(2) && Kfull[3,:] == zeros(2)
    Kstack = vcat(sqrt(3.0)*Kfull,sqrt(0.5)*(2Kfull))
    @test Matrix(k2_operator([Kfull,2Kfull];weights=[3.0,0.5])) ≈ Kstack'*Kstack
end
println("source energies = ",source_E,"; target energies = ",target_E)
println("missing rows K2 eigenvalues = ",eigvals(Hermitian(Gmissing)))
println("closed low-energy target K2 eigenvalues = ",eigvals(Hermitian(Gclosed)))
println("full target K2 eigenvalues = ",eigvals(Hermitian(Gfull)))
println("This tests algebra only; it is not a measured completeness or performance certificate for a physical sector.")
