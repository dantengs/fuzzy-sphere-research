using KrylovKit, LinearAlgebra, Random, Test, TOML
BLAS.set_num_threads(1)
rows=Dict{String,Any}[]
@testset "Precision and orthogonalizers" begin
    for T in (Float32,ComplexF32,Float64,ComplexF64), orth in
            (ClassicalGramSchmidt2(),ModifiedGramSchmidt2(),
             ClassicalGramSchmidtIR(),ModifiedGramSchmidtIR())
        rng=MersenneTwister(73)
        A=randn(rng,T,64,64); A=(A+A')/2
        tol=eps(real(T))^(2/3)
        x=randn(rng,T,64)
        D,V,info=eigsolve(A,x,24,:SR,LockedLanczos(krylovdim=16,tol=tol,
            maxiter=600,orth=orth,verbosity=0))
        W=hcat(V...); res=norm.(eachcol(A*W-W*Diagonal(D)))
        err=maximum(abs.(D-eigvals(Hermitian(A))[1:length(D)]))
        row=Dict("type"=>string(T),"orth"=>string(typeof(orth)),"tol"=>tol,
            "converged"=>info.converged,"returned"=>length(D),"energy_error"=>err,
            "residual_max"=>maximum(res),"orthogonality"=>norm(W'*W-I),
            "numops"=>info.numops,"numiter"=>info.numiter)
        push!(rows,row);println(row);flush(stdout)
        @test info.converged>=24
        @test maximum(res)<=tol*1.01
        @test err<20tol
        @test norm(W'*W-I)<100eps(real(T))*64
    end
end
open(joinpath(@__DIR__,"precision_results.toml"),"w") do io
    TOML.print(io,Dict("cases"=>rows);sorted=true)
end
