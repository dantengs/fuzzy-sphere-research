using TOML, LinearAlgebra
include("highest.jl")
using .SO5HighestFock

function layer_record(z)
    Dict("layer"=>z.layer,"status"=>z.status,
         "channels_exhausted"=>z.channels_exhausted,
         "candidates"=>z.candidates,"accepted"=>z.accepted,
         "ranks_by_L"=>Dict(string(k)=>v for (k,v) in z.ranks_by_L),
         "character_verified"=>z.character_verified,
         "ladder_verified"=>z.ladder_verified,
         "ladder_spot_error"=>z.ladder_spot_error,
         "live_highest_entries"=>z.live_highest_entries,
         "peak_staged_parent_entries"=>z.peak_staged_parent_entries,
         "peak_live_plus_staged_entries"=>z.peak_live_plus_staged_entries,
         "rss_high_water_bytes"=>Int(z.rss_bytes))
end
function certificate_record(c)
    Dict("certified"=>c.certified,"reason"=>c.reason,
         "checked"=>c.checked,
         "expected"=>Dict(string(k)=>v for (k,v) in c.expected),
         "actual"=>Dict(string(k)=>v for (k,v) in c.actual),
         "maximum_SO5_root_1"=>c.root1,
         "maximum_SO5_root_2"=>c.root2,
         "maximum_Lplus"=>c.raising,
         "maximum_orthogonality"=>c.orthogonality,
         "maximum_ladder"=>c.ladder,
         "seconds"=>c.seconds)
end

function main()
started=time();result=nothing;failure=""
try
    result=build_highest_target(8;max_seconds=600.0,max_rss_bytes=8*1024^3,
                                max_live_entries=8_000_000,
                                max_stage_entries=500_000,
                                max_candidate_entries=200_000,
                                max_candidates_per_layer=50_000,
                                max_projection_entries=500_000,
                                rank_complete_early_stop=true,
                                certify_all_completed_layers=true)
catch err
    failure=sprint(showerror,err)
end
report=Dict{String,Any}(
    "scope"=>"Bounded direct N8 Ne16 L2 SO5 singlet C+ low-layer physical attempt; no N8 spectrum claim",
    "N"=>8,"Ne_target"=>16,"L_target"=>2,
    "elapsed_seconds"=>time()-started,
    "rss_high_water_bytes"=>Int(Sys.maxrss()),
    "exception"=>failure,
    "budget"=>Dict("seconds"=>600.0,"rss_bytes"=>8*1024^3,
                   "live_plus_staged_entries"=>8_000_000,
                   "staged_parent_entries"=>500_000,
                   "candidate_entries"=>200_000,
                   "projection_entries"=>500_000))
if result!==nothing
    report["complete"]=result.complete
    report["reason"]=result.reason
    report["pre_C_singlet_rank"]=result.singlet_rank
    report["Cplus_rank"]=result.target_rank
    report["layers"]=[layer_record(z) for z in result.layers]
    report["layer_certificates"]=[certificate_record(c)
                                  for c in result.completed_certificates]
end
open(joinpath(@__DIR__,"n8_direct_layers.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println((get(report,"complete",false),get(report,"reason",failure),
         get(report,"pre_C_singlet_rank",0),get(report,"Cplus_rank",0),
         report["elapsed_seconds"]))
end
main()
