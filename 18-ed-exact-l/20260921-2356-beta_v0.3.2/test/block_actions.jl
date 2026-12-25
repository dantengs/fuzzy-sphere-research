using Test, FuzzySphereCore, LinearAlgebra, SparseArrays, Random
@testset "Shared sparse block actions" begin
    rng=MersenneTwister(921)
    for T in (Float64,ComplexF64), parallel in (false,true)
        A=sprand(rng,T,97,71,.13); B=sprand(rng,T,97,71,.19)
        X=randn(rng,ComplexF64,71,9)
        row=RowSparseAction(A;parallel)
        storage=zeros(ComplexF64,97,18); Y=view(storage,:,2:2:18)
        @test apply!(Y,row,X)===Y
        @test Y≈A*X rtol=2e-14
        H=at(AffineFamily([row,RowSparseAction(B;parallel)],p->[1.,p]),-.37)
        @test apply!(Y,H,X)≈(A-.37B)*X rtol=2e-14
        @test apply(H,X)≈(A-.37B)*X rtol=2e-14
        @test all(iszero,view(storage,:,1:2:17))
    end
end

module DQCPComplexBlockRegression
using Test, LinearAlgebra, Random
import SO5DQCP
import FuzzySphereCore

@testset "DQCP real actions accept complex blocks directly" begin
    rng=MersenneTwister(20260916)
    sector=SO5DQCP.build_sector(4)
    isometry=SO5DQCP.compact_isometry(sector)
    for compact in (false,true), parallel in (false,true)
        A=SO5DQCP.hamiltonian(sector,-0.915;compact,parallel,isometry)
        n=size(A,1)
        # A real-vector oracle avoids relying on either complex block helper.
        eye=Matrix{Float64}(I,n,n)
        dense=hcat([A*view(eye,:,j) for j in 1:n]...)
        X=randn(rng,ComplexF64,n,3)
        storage=zeros(ComplexF64,n,6)
        Y=view(storage,:,2:2:6)
        @test FuzzySphereCore.apply!(Y,A,X)===Y
        @test Y≈dense*X atol=2e-12 rtol=2e-12
        @test all(iszero,view(storage,:,1:2:5))

        # Non-RowSparse affine terms use a separate apply! fallback.
        H=FuzzySphereCore.at(FuzzySphereCore.AffineFamily((A,),p->(p,)),0.73)
        @test FuzzySphereCore.apply!(Y,H,X)===Y
        @test Y≈0.73*(dense*X) atol=2e-12 rtol=2e-12
        @test all(iszero,view(storage,:,1:2:5))
    end
end
end # module DQCPComplexBlockRegression
