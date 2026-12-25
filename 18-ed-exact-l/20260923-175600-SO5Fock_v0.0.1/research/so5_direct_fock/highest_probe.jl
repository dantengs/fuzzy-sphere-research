using TOML, LinearAlgebra
include("highest.jl")
using .SO5HighestFock
const P=SO5HighestFock.P
const D=SO5HighestFock.D

function common_layer(z)
    Dict("layer"=>z.layer,"status"=>z.status,"candidates"=>z.candidates,
         "accepted"=>z.accepted,"products"=>z.products,
         "ranks_by_L"=>Dict(string(k)=>v for (k,v) in z.ranks_by_L),
         "character_verified"=>z.character_verified,
         "maximum_local_gram_order"=>z.maximum_local_gram_order,
         "orthogonalization_inner_products"=>z.orthogonalization_inner_products,
         "seconds"=>z.seconds,"rss_high_water_bytes"=>Int(z.rss_bytes))
end
function high_layer(z)
    merge(common_layer(z),Dict(
        "ladder_verified"=>z.ladder_verified,
        "ladder_spot_error"=>z.ladder_spot_error,
        "ladder_failure_detail"=>Dict(string(k)=>v for (k,v) in pairs(z.ladder_failure_detail)),
        "maximum_accepted_highest_raising_error"=>z.maximum_accepted_highest_raising_error,
        "minimum_accepted_rank_residual"=>z.minimum_accepted_rank_residual,
        "live_highest_entries"=>z.live_highest_entries,
        "peak_staged_parent_entries"=>z.peak_staged_parent_entries,
        "peak_live_plus_staged_entries"=>z.peak_live_plus_staged_entries,
        "unique_highest_fock_support"=>z.unique_highest_fock_support))
end
function all_layer(z)
    merge(common_layer(z),Dict("live_fock_entries"=>z.live_fock_entries,
                               "unique_fock_support"=>z.unique_fock_support,
                               "multiplet_covariance_spot_error"=>z.multiplet_covariance_spot_error))
end

# Warm small-N methods; N6 remains a single bounded attempt per mode.
build_highest_target(4;purify=false)
P.build_parent_target(4)
high4=build_highest_target(4;purify=false)
all4=P.build_parent_target(4)
check4=D.validate_target(high4.basis,4)
high6=build_highest_target(6;purify=false,max_seconds=120.0,max_rss_bytes=4*1024^3,
                           max_live_entries=2_000_000,max_stage_entries=400_000,
                           max_candidate_entries=120_000,max_candidates_per_layer=5_000)
all6=P.build_parent_target(6;max_seconds=60.0,max_live_entries=1_400_000,
                            max_candidate_entries=200_000,
                            max_candidates_per_layer=5_000)

report=Dict(
    "scope"=>"Highest-only vs all-M parent modes; N4 complete, N6 bounded incomplete",
    "highest_N4"=>Dict("complete"=>high4.complete,"singlet_rank"=>high4.singlet_rank,
                       "target_rank"=>high4.target_rank,"wall_seconds"=>high4.wall_seconds,
                       "rss_high_water_bytes"=>Int(high4.rss_bytes),
                       "layers"=>[high_layer(z) for z in high4.layers],
                       "checks"=>check4.checks,"energies"=>check4.energies),
    "all_M_N4"=>Dict("complete"=>all4.complete,"wall_seconds"=>all4.wall_seconds,
                     "rss_high_water_bytes"=>Int(all4.rss_bytes),
                     "layers"=>[all_layer(z) for z in all4.layers]),
    "highest_N6"=>Dict("complete"=>high6.complete,"reason"=>high6.reason,
                       "wall_seconds"=>high6.wall_seconds,
                       "rss_high_water_bytes"=>Int(high6.rss_bytes),
                       "layers"=>[high_layer(z) for z in high6.layers]),
    "all_M_N6"=>Dict("complete"=>all6.complete,"reason"=>all6.reason,
                     "wall_seconds"=>all6.wall_seconds,
                     "rss_high_water_bytes"=>Int(all6.rss_bytes),
                     "layers"=>[all_layer(z) for z in all6.layers]),
    "highest_N6_budget"=>Dict("seconds"=>120.0,"rss_bytes"=>4*1024^3,
                              "live_plus_staged_entries"=>2_000_000,
                              "staged_parent_entries"=>400_000,
                              "candidate_entries"=>120_000,
                              "candidates_per_layer"=>5_000),
    "all_M_N6_budget"=>Dict("seconds"=>60.0,"live_entries"=>1_400_000,
                            "candidate_entries"=>200_000,
                            "candidates_per_layer"=>5_000))
open(joinpath(@__DIR__,"highest_probe.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println("highest N6: $(high6.reason)")
println("all-M N6: $(all6.reason)")
