using LinearAlgebra, TOML
const CODE=normpath(joinpath(@__DIR__,"../.."))
pushfirst!(LOAD_PATH,joinpath(CODE,"models"));pushfirst!(LOAD_PATH,joinpath(CODE,"packages"))
using FuzzySphereCore, SO5DQCP
include(joinpath(CODE,"research/so5_solver_adapter_20260921/adapter.jl"))
const D=SO5DQCP
BLAS.set_num_threads(4)
# Small-N oracle only: dense nullspaces here are not a proposed N10 algorithm.
function probe(N)
    s=D.build_sector(N;two_L=4)
    U=D.compact_isometry(s;C=1,X1=1,X2=1,X=1)
    B=apply(U,Matrix{Float64}(I,size(U,2),size(U,2)))
    Rs=Matrix{Float64}[]
    for (a,b) in ((1,-1),(0,2))
        F=SO5SingletAdapter.rootmatrix(a,b)
        t=D.observable_sector(s;q1=a,q2=b)
        push!(Rs,real.(apply(D.flavour_charge(s,t,F),B)))
    end
    Wfull=nullspace(vcat(Rs...);atol=1e-10)
    rows=[]
    for (label,R) in zip(("root_1_minus1","root_0_2"),Rs)
        sec=@elapsed W=nullspace(R;atol=1e-10)
        Q=B*W
        checks=Dict("target_containment"=>norm(Wfull-W*(W'*Wfull)),"orthogonality"=>norm(Q'*Q-I))
        for (name,A) in (("density",D.BlockAction(s,1.,0.)),("pair",D.BlockAction(s,0.,1.)))
            AQ=apply(A,Q)
            checks[name*"_leakage"]=norm(AQ-Q*(Q'*AQ))
        end
        @assert maximum(values(checks))<2e-8
        push!(rows,Dict("root"=>label,"dimension"=>size(W,2),"nullspace_seconds"=>sec,"checks"=>checks))
    end
    Dict("N"=>N,"compact_dimension"=>size(B,2),"singlet_dimension"=>size(Wfull,2),"partial_spaces"=>rows)
end
result=Dict("scope"=>"Small-N physics test only; dense diagnostic not large-N implementation", "results"=>[probe(N) for N in (4,6)])
open(joinpath(@__DIR__,"partial_root_probe.toml"),"w") do io; TOML.print(io,result);end
TOML.print(stdout,result)
