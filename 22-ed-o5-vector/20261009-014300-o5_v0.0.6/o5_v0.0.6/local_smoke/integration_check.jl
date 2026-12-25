# Development-only check of saved solve/label/OPE artifacts. Never rewrites JLS.
include(joinpath(@__DIR__,"..","common.jl"))
using Test
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
FuzzifiED.NumThreads=1
FuzzifiED.ObsMomIncr=true
BLAS.set_num_threads(1)

function check_frame(family)
    folder=joinpath(@__DIR__,"n4_L0_"*family)
    solve=TOML.parsefile(joinpath(folder,"solve.toml"))
    label=TOML.parsefile(joinpath(folder,"label.toml"))
    @test solve["status"]==label["status"]=="complete"
    @test file_sha(solve["artifact"])==solve["artifact_sha256"]
    @test file_sha(label["artifact"])==label["artifact_sha256"]
    unlabelled=deserialize(solve["artifact"])
    labelled=deserialize(label["artifact"])
    @test labelled.source_frame_sha256==solve["artifact_sha256"]
    @test labelled.config==unlabelled.config
    @test labelled.coupling==unlabelled.coupling
    point=labelled.coupling
    model=build_model(4;U1=point["U1"],h1=point["h1"])
    action,_=make_action(labelled.space,model.hamiltonian;workers=1,native_threads=1)
    fresh_HV=hcat((action*Vector(v) for v in eachcol(labelled.V))...)
    rotation=unlabelled.V'*labelled.V
    frame_error=norm(labelled.V-unlabelled.V*rotation)
    rotated_HV_error=norm(fresh_HV-unlabelled.HV*rotation)/max(1,norm(fresh_HV))
    residuals=[norm(fresh_HV[:,i]-labelled.E[i]*labelled.V[:,i]) for i in eachindex(labelled.E)]
    @test frame_error<1e-10
    @test rotated_HV_error<1e-10
    @test maximum(residuals)<1e-8
    casimir,_=make_action(labelled.space,build_casimir(4).couplings;workers=1,native_threads=1)
    c_residuals=[norm(casimir*Vector(labelled.V[:,i])-labelled.C2[i]*labelled.V[:,i])
                 for i in eachindex(labelled.E)]
    @test maximum(c_residuals)<1e-6
    return Dict("family"=>family,"states"=>length(labelled.E),"status"=>"passed",
                "source_state_hash_verified"=>true,"labelled_state_hash_verified"=>true,
                "frame_reconstruction_error"=>frame_error,
                "saved_HV_rotated_vs_fresh_H_action_relative_error"=>rotated_HV_error,
                "fresh_H_residual_max"=>maximum(residuals),"fresh_C2_residual_max"=>maximum(c_residuals))
end

frames=[check_frame(family) for family in ("neutral","vector","tensor")]
neutral=TOML.parsefile(joinpath(@__DIR__,"ope","neutral_phi.toml"))
tensor=TOML.parsefile(joinpath(@__DIR__,"ope","phi_tensor.toml"))
@test neutral["status"]==tensor["status"]=="complete"
den=complex(neutral["amplitudes_real"][1],neutral["amplitudes_imag"][1])
num=complex(tensor["amplitudes_real"][1],tensor["amplitudes_imag"][1])
lambdaS=neutral["lambda_phi_phi_S_raw"]
lambdaT=abs(num/den)/sqrt(2)
reference=TOML.parsefile(joinpath(@__DIR__,"..","observables_222_tests.toml"))
n4=only(filter(c->c["Norb"]==4,reference["cases"]))["native_amplitudes"]
ds=abs(lambdaS-n4["lambda_S_cluster_norm_ratio"])
dt=abs(lambdaT-n4["lambda_T2_bootstrap_cluster_norm_ratio"])
@test ds<1e-10
@test dt<1e-10
result=Dict("status"=>"passed","scope"=>"development end-to-end integration; root source changed during run; not frozen-release acceptance or performance benchmark",
            "frames"=>frames,"lambda_phi_phi_S_raw"=>lambdaS,"lambda_phi_phi_T2_raw_bootstrap"=>lambdaT,
            "lambda_S_native_reference_absolute_error"=>ds,"lambda_T2_native_reference_absolute_error"=>dt,
            "neutral_forward_reverse_error"=>neutral["adjoint_amplitude_error"],
            "tensor_forward_reverse_error"=>tensor["adjoint_amplitude_error"],
            "existing_JLS_overwritten"=>false)
open(joinpath(@__DIR__,"integration_check.toml"),"w") do io
    TOML.print(io,result)
end
println("INTEGRATION_CHECK_PASS lambda_S=",lambdaS," lambda_T2=",lambdaT,
        " errors=",(ds,dt))
