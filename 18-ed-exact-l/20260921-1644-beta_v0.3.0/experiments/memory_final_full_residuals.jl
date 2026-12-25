using FuzzySphereCore, LinearAlgebra, Serialization, TOML
import SO5DQCP
BLAS.set_num_threads(1)
include(joinpath(abspath(ARGS[1]),"experiments","n8_pipeline.jl"))
function check(N,theta,root,out)
    prepare,_=model_preparation("dqcp",N)
    r=Dict{String,Any}("N"=>N,"V0"=>theta,"core_source"=>pathof(FuzzySphereCore),"model_source"=>pathof(SO5DQCP))
    for (key,L,vector) in (("scalar",0,false),("descendant",1,false),("stress",2,false),("vector",0,true))
        p=prepare(L;vector)
        fullH=SO5DQCP.hamiltonian(p.space,theta;parallel=true)
        fullC=SO5DQCP.so5_casimir(p.space;parallel=true)
        for name in (key,key*"_expanded")
            path=joinpath(root,name*".jls");isfile(path) || continue
            states=deserialize(path)
            h=Float64[];c=Float64[]
            for j in eachindex(states.E)
                x=apply(p.U,view(states.V,:,j))
                push!(h,norm(apply(fullH,x)-states.E[j]*x))
                push!(c,norm(apply(fullC,x)-states.C2[j]*x))
            end
            r[name]=Dict("states"=>length(states.E),"full_H_residuals"=>h,"full_C2_residuals"=>c,
                "maximum_full_H_residual"=>maximum(h;init=0.),"maximum_full_C2_residual"=>maximum(c;init=0.))
            open(out,"w") do io;TOML.print(io,r;sorted=true);end
            println((name,maximum_H=maximum(h;init=0.),maximum_C2=maximum(c;init=0.)));flush(stdout)
            maximum(h;init=0.)<2e-7 || error("full H residual failed: $name")
            maximum(c;init=0.)<2e-5 || error("full C2 residual failed: $name")
        end
    end
    r["complete"]=true
    open(out,"w") do io;TOML.print(io,r;sorted=true);end
end
check(parse(Int,ARGS[2]),parse(Float64,ARGS[3]),ARGS[4],ARGS[5])
