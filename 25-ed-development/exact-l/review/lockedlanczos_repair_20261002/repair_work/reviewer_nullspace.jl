using KrylovKit, LinearAlgebra, Random, TOML
BLAS.set_num_threads(1)
rows=Dict{String,Any}[]
for (n,r,k,m) in ((32,16,32,8),(32,16,35,8),(32,16,35,36),(32,1,35,8),(64,32,65,12))
    Q=Matrix(qr(randn(MersenneTwister(417),n,n)).Q)
    A=Q*Diagonal(vcat(collect(1.:r),zeros(n-r)))*Q'
    D,V,info=eigsolve(A,randn(MersenneTwister(12),n),k,:LR,LockedLanczos(;krylovdim=m,tol=1e-10,maxiter=600,verbosity=0))
    row=Dict("case"=>"n$(n)_r$(r)_k$(k)_m$(m)","converged"=>info.converged,"returned"=>length(D),
        "orthogonality"=>norm(hcat(V...)'*hcat(V...)-I),"maxresidual"=>maximum(info.normres),
        "values"=>D,"iterations"=>info.numiter)
    push!(rows,row);println(row);flush(stdout)
    open(joinpath(@__DIR__,"reviewer_nullspace_results.toml"),"w") do io;TOML.print(io,Dict("cases"=>rows));end
end
