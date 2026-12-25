using KrylovKit, LinearAlgebra, Random, TOML
BLAS.set_num_threads(1)
label=ARGS[1]
rows=Dict{String,Any}[]
Q=Matrix(qr(randn(MersenneTwister(92),64,64)).Q)
for (name,A) in (("diagonal",Diagonal(collect(1.0:64))),
                ("rotated",Q*Diagonal(collect(1.0:64))*Q'),
                ("negative_diagonal",Diagonal(collect(1.0:64).-1000)))
    x=normalize(randn(MersenneTwister(42),64))
    calls=Ref(0);action=v->(calls[]+=1;A*v)
    D,V,info=eigsolve(action,x,24,:SR,LockedLanczos(krylovdim=12,
        tol=1e-10,maxiter=600,verbosity=0))
    res=[norm(A*v-d*v) for (d,v) in zip(D,V)]
    err=maximum(abs.(D-eigvals(Hermitian(Matrix(A)))[1:length(D)]))
    push!(rows,Dict("case"=>name,"version"=>label,"requested"=>24,"m"=>12,
        "converged"=>info.converged,"returned"=>length(D),"energy_error"=>err,
        "actual_residual_max"=>maximum(res),"reported_residual_max"=>maximum(info.normres),
        "orthogonality"=>norm(hcat(V...)'*hcat(V...)-I),"numops"=>info.numops,
        "actual_calls"=>calls[],"numiter"=>info.numiter))
end
open(joinpath(@__DIR__,"comparison_"*label*".toml"),"w") do io
    TOML.print(io,Dict("source"=>pathof(KrylovKit),"cases"=>rows);sorted=true)
end
foreach(println,rows)
