using KrylovKit, LinearAlgebra, Random, TOML
BLAS.set_num_threads(1)
rows=Dict{String,Any}[]
function probe(name,A,x,k,m;tol=1e-10,which=:SR,maxiter=100,orth=ModifiedGramSchmidtIR())
    row=Dict{String,Any}("case"=>name,"requested"=>k,"dimension"=>size(A,1),"krylovdim"=>m,"tol"=>tol)
    try
        D,V,info=eigsolve(A,x,k,which,LockedLanczos(;krylovdim=m,tol,tol_lock=tol/1000,maxiter,orth,verbosity=0))
        W=hcat(V...);rs=[norm(A*v-d*v) for (d,v) in zip(D,V)]
        pfx=findfirst(>(tol),rs);prefix=isnothing(pfx) ? length(rs) : pfx-1
        exact=eigvals(Hermitian(Matrix(A)));by,rev=KrylovKit.eigsort(which);sort!(exact;by,rev)
        merge!(row,Dict("returned"=>length(D),"converged"=>info.converged,"prefix"=>prefix,
            "orthogonality"=>norm(W'*W-I),"maxresidual"=>maximum(rs),"values"=>D,
            "residuals"=>rs,"energy_error"=>length(D)<=length(exact) ? maximum(abs.(D-exact[1:length(D)])) : Inf,
            "iterations"=>info.numiter))
    catch e
        row["error"]=sprint(showerror,e)
    end
    push!(rows,row);println(row);flush(stdout)
    open(joinpath(@__DIR__,"reviewer_results.toml"),"w") do io;TOML.print(io,Dict("cases"=>rows));end
end
for T in (Float64,ComplexF64,Float32,ComplexF32),n in (8,32)
    Q=Matrix(qr(randn(MersenneTwister(817),T,n,n)).Q)
    A=Q*Diagonal(T.(collect(1:n)))*Q'
    x=randn(MersenneTwister(18),T,n)
    probe("overfull_$(T)_$n",A,x,n+3,n+4;tol=T<:Union{Float32,ComplexF32} ? 1e-4 : 1e-10)
end
for shift in (0.,1e10,1e14,1e16)
    A=[shift 1.;1. shift]
    probe("shift_$shift",A,[1.,0.],2,3;tol=1e-10)
end
Q=Matrix(qr(randn(MersenneTwister(341),ComplexF64,48,48)).Q)
A=Q*Diagonal(collect(-23.:24.))*Q';x=randn(MersenneTwister(49),ComplexF64,48)
probe("custom_center",A,x,18,10;which=EigSorter(x->abs(x-2.2);rev=false),maxiter=600)
for seed in 1:15
    Q=Matrix(qr(randn(MersenneTwister(seed),32,32)).Q)
    A=Q*Diagonal(vcat(1.:8.,8 .+ collect(1:24)*1e-3))*Q'
    probe("loose_prefix_$seed",A,randn(MersenneTwister(3),32),12,8;tol=1e-4,maxiter=30)
end
