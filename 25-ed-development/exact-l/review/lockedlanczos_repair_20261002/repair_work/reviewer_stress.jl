using KrylovKit, LinearAlgebra, Random, TOML
BLAS.set_num_threads(1)
rows=Dict{String,Any}[]
for orth in (ModifiedGramSchmidtIR(),ModifiedGramSchmidt2(),ClassicalGramSchmidt(),ModifiedGramSchmidt()), T in (Float64,ComplexF64)
    for seed in 1:3
        Q=Matrix(qr(randn(MersenneTwister(seed),T,64,64)).Q)
        A=Q*Diagonal(collect(1.:64.))*Q';x=randn(MersenneTwister(42),T,64)
        D,V,info=eigsolve(A,x,40,:SR,LockedLanczos(;krylovdim=8,tol=1e-8,maxiter=500,orth,verbosity=0))
        row=Dict("case"=>"$(typeof(orth))_$(T)_$seed","converged"=>info.converged,"returned"=>length(D),
            "orthogonality"=>norm(hcat(V...)'*hcat(V...)-I),"maxresidual"=>maximum(info.normres),
            "energy_error"=>maximum(abs.(D-collect(1:length(D)))),"iterations"=>info.numiter)
        push!(rows,row);println(row);flush(stdout)
        open(joinpath(@__DIR__,"reviewer_stress_results.toml"),"w") do io;TOML.print(io,Dict("cases"=>rows));end
    end
end
for shift in (0.,1.,1e6)
    A=Diagonal(vcat(fill(1.0+shift,10),fill(2.0+shift,10)))
    D,V,info=eigsolve(A,ones(20),12,:SR,LockedLanczos(;krylovdim=6,tol=1e-10,maxiter=100,verbosity=0))
    row=Dict("case"=>"degenerate_$shift","converged"=>info.converged,"returned"=>length(D),
        "orthogonality"=>norm(hcat(V...)'*hcat(V...)-I),"maxresidual"=>maximum(info.normres),"values"=>D)
    push!(rows,row);println(row)
end
A=[0. 1 0 0;1 0 .6 0;0 .6 2 1;0 0 1 3]
D,V,info=eigsolve(A,[1.,0,0,0],3,:SR,LockedLanczos(;krylovdim=2,tol=.5,tol_lock=.5,maxiter=100,verbosity=0))
push!(rows,Dict("case"=>"original_nl_equals_K_witness","converged"=>info.converged,"returned"=>length(D),"residuals"=>info.normres,"values"=>D))
for row in rows
    open(joinpath(@__DIR__,"reviewer_stress_results.toml"),"w") do io;TOML.print(io,Dict("cases"=>rows));end
end
