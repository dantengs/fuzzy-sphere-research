using Test, TOML, LinearAlgebra
include("highest.jl")
using .SO5HighestFock
const D=SO5HighestFock.D

function record(z)
    Dict("layer"=>z.layer,"status"=>z.status,"candidates"=>z.candidates,
         "accepted"=>z.accepted,"products"=>z.products,
         "ranks_by_L"=>Dict(string(k)=>v for (k,v) in z.ranks_by_L),
         "character_verified"=>z.character_verified,
         "ladder_verified"=>z.ladder_verified,
         "ladder_spot_error"=>z.ladder_spot_error,
         "live_highest_entries"=>z.live_highest_entries,
         "peak_staged_parent_entries"=>z.peak_staged_parent_entries,
         "peak_live_plus_staged_entries"=>z.peak_live_plus_staged_entries,
         "purified_columns"=>z.purified_columns,
         "projection_iterations"=>z.projection_iterations,
         "projection_seconds"=>z.projection_seconds,
         "maximum_projection_correction_norm"=>z.maximum_projection_correction_norm,
         "peak_projection_sparse_entries"=>z.peak_projection_sparse_entries,
         "seconds"=>z.seconds,"rss_high_water_bytes"=>Int(z.rss_bytes))
end

warm=build_highest_target(4)
four=build_highest_target(4)
reference=[11.258669497628308,14.325675977214143,
           15.624067052678782,19.804987472478768]
checks=D.validate_target(four.basis,4;reference)
@test four.complete && four.singlet_rank==6 && four.target_rank==4
@test all(z->z.character_verified && z.ladder_verified,four.layers)
@test maximum(values(checks.checks))<2e-10

six=build_highest_target(6;max_seconds=120.0,max_rss_bytes=4*1024^3,
                          max_live_entries=2_000_000,max_stage_entries=400_000,
                          max_candidate_entries=120_000,max_candidates_per_layer=5_000)
@test !six.complete
@test length(six.layers)>=4
@test all(z->z.character_verified && z.ladder_verified,six.layers[1:4])
@test sum(values(six.layers[4].ranks_by_L))==354
@test six.layers[4].ladder_spot_error<2e-8

report=Dict(
    "scope"=>"Matrix-free ambient highest-weight projection after every accepted MGS column; N4 complete, N6 bounded incomplete",
    "N4"=>Dict("complete"=>four.complete,"singlet_rank"=>four.singlet_rank,
               "target_rank"=>four.target_rank,"wall_seconds"=>four.wall_seconds,
               "rss_high_water_bytes"=>Int(four.rss_bytes),
               "energies"=>checks.energies,"checks"=>checks.checks,
               "layers"=>[record(z) for z in four.layers]),
    "N6"=>Dict("complete"=>six.complete,"reason"=>six.reason,
               "wall_seconds"=>six.wall_seconds,
               "rss_high_water_bytes"=>Int(six.rss_bytes),
               "layers"=>[record(z) for z in six.layers]),
    "N6_budget"=>Dict("seconds"=>120.0,"rss_bytes"=>4*1024^3,
                      "live_plus_staged_entries"=>2_000_000,
                      "staged_parent_entries"=>400_000,
                      "candidate_entries"=>120_000,
                      "projection_entries_per_vector"=>300_000,
                      "candidates_per_layer"=>5_000))
open(joinpath(@__DIR__,"purified_probe.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println("N6 stopped: $(six.reason)")
