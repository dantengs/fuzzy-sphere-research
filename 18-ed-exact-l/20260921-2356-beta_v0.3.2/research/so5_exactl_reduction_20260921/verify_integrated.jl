using LinearAlgebra, Serialization, TOML
const CODE=normpath(joinpath(@__DIR__,"../.."))
pushfirst!(LOAD_PATH,joinpath(CODE,"models"));pushfirst!(LOAD_PATH,joinpath(CODE,"packages"))
using FuzzySphereCore
include("action.jl");using .ExactLReducedAction
include(joinpath(@__DIR__,"../so5_solver_adapter_20260921/adapter.jl"))
BLAS.set_num_threads(4)
results=[]
for N in (4,6)
    p=deserialize(joinpath(@__DIR__,"local_N$N/reduced.jls"))
    old=SO5SingletAdapter.load_operator(joinpath(@__DIR__,"../so5_solver_adapter_20260921/local_N$N/operator_N$N.jls"))
    checks=Dict{String,Float64}()
    for g in (-0.9437,-0.8904,0.,0.31)
        A=ReducedAction(p.Hd,p.Hp,g)
        @assert ishermitian(A)
        exact=eigvals(Hermitian(old.density+g*old.pair))
        checks["full_spectrum_$g"]=maximum(abs.(eigvals(Hermitian(dense_matrix(A)))-exact))
        states=lowest_states(A;nev=min(3,size(A,1)),method=:iterative,tol=1e-10,atol=2e-8,maxiter=1200,maxspace=64)
        checks["iterative_energy_$g"]=maximum(abs.(states.E-exact[1:length(states.E)]))
        checks["iterative_residual_$g"]=norm(apply(A,states.V)-states.V*Diagonal(states.E))
    end
    @assert maximum(values(checks))<2e-8
    push!(results,Dict("N"=>N,"dimension"=>size(p.Hd,1),"checks"=>checks))
end
open(joinpath(@__DIR__,"integrated_validation.toml"),"w") do io
    TOML.print(io,Dict("status"=>"PASS_SMALL_N_INTEGRATED_ITERATIVE_SOLVER","results"=>results))
end
println(results)
