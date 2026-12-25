using KrylovKit,LinearAlgebra,TOML
A=[0.0 1.0 0.0 0.0;1.0 0.0 0.6 0.0;0.0 0.6 2.0 1.0;0.0 0.0 1.0 3.0]
x=[1.0,0.0,0.0,0.0]
result=Dict{String,Any}("matrix_rows"=>[collect(r) for r in eachrow(A)],"x"=>x,
    "requested"=>3,"krylovdim"=>2,"tol"=>0.5,"tol_lock"=>0.5,
    "analytic_active_ritz_values"=>[-1.0,1.0],"analytic_beta"=>0.6,
    "analytic_ritz_residuals"=>fill(0.6/sqrt(2),2))
try
    eigsolve(A,x,3,:SR,LockedLanczos(krylovdim=2,tol=0.5,tol_lock=0.5,maxiter=10,verbosity=0))
    result["outcome"]="unexpected_no_exception"
catch e
    result["outcome"]=string(typeof(e));result["message"]=sprint(showerror,e)
    result["stack"]=sprint(show,stacktrace(catch_backtrace()))
end
open(joinpath(@__DIR__,"results","bounds_witness.toml"),"w") do io
    TOML.print(io,result;sorted=true)
end
println(result["outcome"]," ",get(result,"message",""))
