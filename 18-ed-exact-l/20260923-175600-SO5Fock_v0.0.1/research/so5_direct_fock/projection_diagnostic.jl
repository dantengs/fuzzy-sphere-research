using TOML, LinearAlgebra
include("highest.jl")
using .SO5HighestFock
const H=SO5HighestFock
const D=H.D

base=H.build_highest_target(6;max_seconds=120.0,max_rss_bytes=4*1024^3,
                          max_live_entries=2_000_000,max_stage_entries=400_000,
                          max_candidate_entries=120_000,max_candidates_per_layer=5_000,
                          retain_partial_layer=true,purify=false)
@assert !base.complete && base.layers[end].status=="ladder_stop"
detail=base.layers[end].ladder_failure_detail
J=detail.J;index=detail.index;M=detail.M
v=base.partial_layer[J][index]
projection=H.project_highest(v,6;max_seconds=60.0,max_rss_bytes=4*1024^3,
                            max_entries=300_000,max_iter=60)

report=Dict{String,Any}("base_reason"=>base.reason,"J"=>J,"index"=>index,"M"=>M,
    "projection_complete"=>projection.complete,"projection_reason"=>projection.reason,
    "rhs_norm"=>projection.rhs_norm,"cg_residual"=>projection.final_residual,
    "explicit_operator_residual"=>projection.operator_residual,
    "cg_iterations"=>projection.iterations,"cg_peak_sparse_entries"=>projection.max_entries,
    "cg_seconds"=>projection.seconds,"cg_trace"=>projection.trace)
if projection.complete
    clean=projection.clean
    stage,_=H.materialize_multiplet(clean,6,J,Inf,typemax(Int),400_000;min_M=M)
    covariance,where=H.stage_covariance_error(stage,J,6)
    difference=copy(clean);D.add_scaled!(difference,v,-1.0;trim=false)
    prior=base.partial_layer[J][1:index-1]
    prior_overlap=maximum(abs(D.dot_sparse(b,clean)) for b in prior;init=0.0)
    weights_ok=all(count_ones(s)==8 &&
        sum((2m-5)*count_ones((s>>(4m))&UInt64(15)) for m in 0:5)==2J
        for s in keys(clean))
    report["correction_norm"]=projection.correction_norm
    report["clean_difference_norm"]=D.norm_sparse(difference)
    report["overlap_original"]=D.dot_sparse(v,clean)
    report["prior_block_overlap_max"]=prior_overlap
    report["Fock_Ne8_M4_ok"]=weights_ok
    report["clean_Lplus"]=D.norm_sparse(D.raising(clean,6))
    report["lowered_covariance_max"]=covariance
    report["lowered_covariance_M"]=where.M
    report["lowered_covariance_kind"]=where.kind
    report["original_Lplus"]=D.norm_sparse(D.raising(v,6))
    report["original_lowered_covariance_max"]=base.layers[end].ladder_spot_error
    root1=((0,1,1.0),(3,2,-1.0));root2=((1,3,1.0),)
    report["original_SO5_root1"]=D.norm_sparse(D.root_action(v,6,root1))
    report["clean_SO5_root1"]=D.norm_sparse(D.root_action(clean,6,root1))
    report["original_SO5_root2"]=D.norm_sparse(D.root_action(v,6,root2))
    report["clean_SO5_root2"]=D.norm_sparse(D.root_action(clean,6,root2))
end
open(joinpath(@__DIR__,"projection_diagnostic.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println(report)
