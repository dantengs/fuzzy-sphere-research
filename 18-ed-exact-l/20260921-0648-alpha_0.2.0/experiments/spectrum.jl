# Small physical calculation: spectra first, then reuse vectors for insertions.
include(joinpath(@__DIR__,"..","scripts","load.jl"))
using FuzzySphereCore, LinearAlgebra, TOML
import SO5DQCP, O5Vector
BLAS.set_num_threads(1)
out=joinpath(@__DIR__,"..","results")
mkpath(out)

function save_result(name,data)
    target=joinpath(out,name*".toml")
    temp=target*".tmp"
    open(temp,"w") do io
        TOML.print(io,data;sorted=true)
    end
    mv(temp,target;force=true)
end
function basic_result(s)
    Dict{String,Any}("energies"=>s.E,"normalized_residuals"=>s.residuals,
        "absolute_residuals"=>s.info.absolute_residuals,"dimension"=>size(s.V,1),
        "solver"=>string(s.info.method),"julia_version"=>string(VERSION))
end
matrix_data(M)=Dict("real"=>collect.(eachrow(real.(M))),"imag"=>collect.(eachrow(imag.(M))))

dqcp_sector=SO5DQCP.build_sector(4)
dqcp_family=SO5DQCP.affine_family(dqcp_sector;compact=true)
dqcp_cache=SpectrumCache(dqcp_family)
dqcp=cached_lowest!(dqcp_cache,-0.915;nev=6,tol=1e-10)
data=basic_result(dqcp)
merge!(data,Dict("model"=>"SO5 DQCP","Norb"=>4,"Nf"=>4,"Ne"=>8,
    "V0"=>-0.915,"sector"=>"L=0, q1=q2=0, C+ W+++"))
save_result("dqcp_spectrum",data)
# Pair interaction is a scalar microscopic observable / HF derivative.
data["Hpair_matrix_elements"]=matrix_data(matrix_elements(dqcp_family.terms[2],dqcp,dqcp))
data["observable_scope"]="microscopic Hpair; no CFT OPE normalization assumed"
save_result("dqcp_spectrum",data)

terms=O5Vector.model_terms(4)
prepared=O5Vector.prepare(4;terms)
theta=(U1=0.197,h1=-0.0985)
cache=SpectrumCache(prepared.family)
states=cached_lowest!(cache,theta;nev=8,tol=1e-10)
data=basic_result(states)
merge!(data,Dict("model"=>"O5 vector","Norb"=>4,"Nf"=>6,"Ne"=>4,
    "U1"=>theta.U1,"h1"=>theta.h1,"sector"=>"q1=q2=0, vector parity=0, Ry=+1"))
for label in (:L2,:C2)
    O=getproperty(prepared.observables,label)
    OV=apply(O,states.V)
    values=real.(diag(states.V'*OV))
    data[string(label)]=values
    data[string(label)*"_state_residual"]=[norm(OV[:,j]-values[j]*states.V[:,j]) for j in eachindex(values)]
end
save_result("o5_spectrum",data)
scalar=O5Vector.transition(prepared.space,prepared.space;channel=:field,l=0,terms)
data["field_matrix_elements"]=matrix_data(matrix_elements(scalar,states,states))
target=O5Vector.prepare(4;parity=1,terms)
target_states=lowest_states(at(target.family,theta);nev=min(8,length(target.space)),tol=1e-10)
vector=O5Vector.transition(prepared.space,target.space;channel=:vector,component=5,l=0,terms)
data["vector_target_energies"]=target_states.E
data["vector_matrix_elements"]=matrix_data(matrix_elements(vector,states,target_states))
data["observable_scope"]="microscopic spherical components, R^2=N; no normalized CFT OPE claim"
data["source_spectrum_reused"]=(cached_lowest!(cache,theta;nev=8)===states)
save_result("o5_spectrum",data)
println((dqcp_E0=dqcp.E[1],o5_E0=states.E[1],o5_vector_E0=target_states.E[1],
    output=abspath(out),source_spectrum_reused=data["source_spectrum_reused"]))
