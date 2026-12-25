using KrylovKit, LinearAlgebra, Random, Test, TOML
BLAS.set_num_threads(1)
rows=Dict{String,Any}[]
@testset "Honest nonconvergence and scalar-subspace limits" begin
    Q=Matrix(qr(randn(MersenneTwister(92),64,64)).Q)
    A=Q*Diagonal(vcat(collect(1:16).*1e-5,collect(1.0:48)))*Q'
    for (label,M,x,k,m,it) in (("cluster_narrow_restart",A,
            normalize(randn(MersenneTwister(42),64)),32,24,2000),
            ("invariant_initial_vector",Diagonal(collect(1.0:64)),
             Float64[i==1 for i in 1:64],3,12,100))
        D,V,info=eigsolve(M,x,k,:SR,LockedLanczos(krylovdim=m,tol=1e-9,maxiter=it,verbosity=0))
        actual=[norm(M*v-d*v) for (d,v) in zip(D,V)]
        row=Dict("case"=>label,"requested"=>k,"returned"=>length(D),
            "converged"=>info.converged,"true_count"=>count(<=(1e-9),actual),
            "actual_residual_max"=>maximum(actual),"numops"=>info.numops,"numiter"=>info.numiter)
        push!(rows,row);println(row)
        @test info.converged==count(<=(1e-9),actual)
        @test info.converged<k
        @test norm(hcat(V...)'*hcat(V...)-I)<1e-10
    end
end
open(joinpath(@__DIR__,"limits_results.toml"),"w") do io
    TOML.print(io,Dict("cases"=>rows);sorted=true)
end
