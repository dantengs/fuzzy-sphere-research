include(joinpath(@__DIR__,"..","scripts","load.jl"))
using O5Vector, FuzzySphereCore, LinearAlgebra, Test, TOML
BLAS.set_num_threads(1)
terms=model_terms(4)
source=prepare(4;terms)
target=prepare(4;ry=-1,terms)
theta=(U1=0.197,h1=-0.0985)
s=lowest_states(at(source.family,theta);nev=length(source.space),method=:dense,tol=1e-10)
t=lowest_states(at(target.family,theta);nev=length(target.space),method=:dense,tol=1e-10)
result=singlet_conformal(source,target,s,t;theta,threshold=0.25)
@test result.complete_source && result.complete_target
@test norm(result.fit.residual)<1e-8
@test result.diagnostic_fit.calibration ≈ sqrt(2result.delta_s) atol=1e-8
@test result.raw.calibration ≈ sqrt(2result.delta_s) atol=1e-8
@test result.diagnostic_fit.K2 ≈ 3result.diagnostic_fit.K'*result.diagnostic_fit.K atol=1e-10
@test norm(result.diagnostic_fit.projection.states.V'*result.diagnostic_fit.projection.states.V-I)<1e-10
@test !result.fit_accepted # N4 has no independent third-descendant anchor.
@test result.raw.projection.k2_eigenvalues ≈ [0.,0.,0.,0.,2.145387518855364] atol=1e-10
@test result.raw.projection.states.E ≈ [0.,0.10654557649672503,
                                      0.2628330987360806,0.41236498543769734] atol=1e-10
@test length(result.scalars)==5 && length(result.vectors)==1
println("N4 full 00p/00m dimensions: ",length(source.space)," / ",length(target.space))
println("alpha=",result.alpha," delta_s=",result.delta_s," L1 singlet dimensions=",result.anchor_dimensions)
println("fit coefficients=",result.fit.coefficients," rank=",result.fit.rank,
        " residual=",norm(result.fit.residual)," third bracketed=",result.third_bracketed,
        " accepted=",result.fit_accepted)
for name in (:raw,:diagnostic_fit)
    p=getproperty(result,name)
    println(name," vacuum leakage=",p.vacuum_leakage," K2=",p.projection.k2_eigenvalues,
            " projected gaps=",p.projection.states.E," gap=",p.projection.gap,
            " H residuals=",p.projection.states.residuals)
end
vector=prepare(4;q1=1,parity=1,terms)
v=lowest_states(at(vector.family,theta);nev=length(vector.space),method=:dense,tol=1e-10)
vl=resolve_quantum_numbers(v,vector.observables)
phi_index=findfirst(i->abs(vl.L2[i])<1e-7 && abs(vl.C2[i]-2)<1e-7,eachindex(vl.E))
phi=vl.V[:,phi_index]
O=transition(source.space,vector.space;channel=:vector,component=1,l=0,terms)
vacuum=result.source.V[:,result.anchors.vacuum]
singlet=result.source.V[:,result.anchors.singlet]
ope_unprojected=singlet_ope_ratio(O,vacuum,singlet,phi)
ope_projected=singlet_ope_ratio(O,result.raw.lifted[:,1],result.raw.lifted[:,2],phi)
@test isfinite(ope_unprojected) && isfinite(ope_projected)
@test ope_unprojected ≈ 0.24522156771372594 atol=1e-10
@test ope_projected ≈ ope_unprojected atol=1e-10
println("finite-N microscopic singlet estimator: unprojected=",ope_unprojected,
        " raw-K projected=",ope_projected)

saved=Dict{String,Any}("N"=>4,"U1"=>theta.U1,"h1"=>theta.h1,
    "alpha"=>result.alpha,"delta_s"=>result.delta_s,"complete_source"=>true,
    "complete_target"=>true,"fit_accepted"=>result.fit_accepted,
    "ope_unprojected"=>ope_unprojected,"ope_raw_k_projected"=>ope_projected,
    "ope_interpretation"=>"finite-N microscopic-normalized estimator")
for name in (:raw,:diagnostic_fit)
    p=getproperty(result,name)
    saved[string(name)]=Dict("vacuum_leakage"=>p.vacuum_leakage,
        "calibration"=>p.calibration,"k2_eigenvalues"=>p.projection.k2_eigenvalues,
        "projected_gaps"=>p.projection.states.E,"H_residuals"=>p.projection.states.residuals)
end
saved["diagnostic_fit"]["coefficients"]=result.fit.coefficients
saved["diagnostic_fit"]["rank"]=result.fit.rank
saved["diagnostic_fit"]["accepted"]=result.fit_accepted
saved["diagnostic_fit"]["residual_norm"]=norm(result.fit.residual)
saved["diagnostic_fit"]["third_bracketed"]=result.third_bracketed
output=joinpath(@__DIR__,"..","results","o5_conformal.toml")
mkpath(dirname(output))
open(output,"w") do io
    TOML.print(io,saved;sorted=true)
end
println("Saved ",output)
