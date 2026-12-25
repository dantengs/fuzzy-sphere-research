using Test, LinearAlgebra, Random, FuzzySphereCore

@testset "Block orthogonalization retains small independent innovations" begin
    rng=MersenneTwister(903)
    n=256; oldrank=24; incoming=6
    U=Matrix(qr(randn(rng,ComplexF64,n,oldrank+incoming)).Q)
    old=U[:,1:oldrank]; new=U[:,oldrank+1:oldrank+incoming]
    # Large components in the old space, duplicated columns, and a direction
    # whose 1e-10 innovation must not disappear after normalization.
    X=hcat(old[:,1]+new[:,1],old[:,2]+new[:,1]+1e-10new[:,2],
           im*new[:,3],-new[:,3],new[:,4],1e-9new[:,5],new[:,6])
    Q=zeros(ComplexF64,n,oldrank+incoming+2);Q[:,1:oldrank]=old
    W=Matrix{ComplexF64}(undef,n,4);C=Matrix{ComplexF64}(undef,size(Q,2),4)
    rank=FuzzySphereCore._append_block_orthogonal!(Q,W,C,oldrank,X)
    @test rank==oldrank+incoming
    @test norm(Q[:,1:rank]'*Q[:,1:rank]-I)<2e-12
    @test minimum(svdvals(new'*Q[:,oldrank+1:rank]))>1-1e-10
    @test norm(Q[:,1:oldrank]-old)==0
end

@testset "Restarted block Ritz: clustered multiplicities and complex seeds" begin
    for (n,T) in ((256,Float64),(384,ComplexF64))
        rng=MersenneTwister(n)
        U=Matrix(qr(randn(rng,T,n,n)).Q)
        spectrum=vcat(zeros(3),fill(1e-4,3),collect(range(.5,8.;length=n-6)))
        H=Hermitian(U*Diagonal(spectrum)*U')
        oracle=eigen(H)
        # Deliberately suggest high excited eigenvectors with almost redundant
        # phases; the reserved unseeded directions must still find the low space.
        seeds=hcat(im*U[:,end],U[:,end]+1e-10U[:,end-1],U[:,end-2])
        for orthogonalization in (:mgs,:block)
            s=lowest_states(H;nev=6,method=:iterative,seed=seeds,
                maxspace=64,maxiter=500,tol=1e-9,atol=1e-9,orthogonalization)
            @test s.E ≈ oracle.values[1:6] atol=2e-10
            @test minimum(svdvals(oracle.vectors[:,1:6]'*s.V))>1-2e-9
            @test norm(s.V'*s.V-I)<2e-11
            direct=[norm(H*s.V[:,j]-s.E[j]*s.V[:,j]) for j in 1:6]
            @test direct ≈ s.info.absolute_residuals atol=1e-13
            @test maximum(direct)<=1e-9
            @test s.info.restarts>0
            @test s.info.orthogonalization==orthogonalization
            @test all(t->isfinite(t)&&t>=0,values(s.info.phase_seconds))
        end
    end
end

@testset "Block append respects capacity and exact dependence" begin
    rng=MersenneTwister(812)
    Q=Matrix(qr(randn(rng,64,8)).Q)[:,1:8]
    basis=zeros(64,10);basis[:,1:8]=Q
    W=zeros(64,4);C=zeros(10,4)
    @test FuzzySphereCore._append_block_orthogonal!(basis,W,C,8,Q)==8
    rank=FuzzySphereCore._append_block_orthogonal!(basis,W,C,8,randn(rng,64,7))
    @test rank==10
    @test norm(basis'*basis-I)<1e-12
    @test_throws ArgumentError lowest_states(Matrix{Float64}(I,4,4);nev=2,orthogonalization=:unknown)
end
