using TOML
include("parent.jl")
using .SO5ParentFock
const D=SO5ParentFock.D

function report_layer(z)
    Dict("layer"=>z.layer,"status"=>z.status,"candidates"=>z.candidates,
         "nonzero"=>z.nonzero,"accepted"=>z.accepted,"products"=>z.products,
         "ranks_by_L"=>Dict(string(k)=>v for (k,v) in z.ranks_by_L),
         "character_verified"=>z.character_verified,
         "character_seconds"=>z.character_seconds,
         "live_fock_entries"=>z.live_fock_entries,
         "unique_fock_support"=>z.unique_fock_support,
         "maximum_component_support"=>z.maximum_component_support,
         "maximum_local_gram_order"=>z.maximum_local_gram_order,
         "gram_matrix_allocated"=>z.gram_matrix_allocated,
         "orthogonalization_inner_products"=>z.orthogonalization_inner_products,
         "multiplet_covariance_spot_error"=>z.multiplet_covariance_spot_error,
         "seconds"=>z.seconds,"rss_high_water_bytes"=>Int(z.rss_bytes))
end

# Warm both implementations so their local construction timing is less
# dominated by first-call compilation. These are still single-run timings.
build_parent_target(4)
D.build_target(4)
parent4=build_parent_target(4)
path4,pathmeta=D.build_target(4)
check4=D.validate_target(parent4.basis,4)
parent6=build_parent_target(6;max_seconds=60.0,max_live_entries=1_400_000,
                             max_candidate_entries=200_000,
                             max_candidates_per_layer=5_000)

report=Dict(
    "scope"=>"Warm local N4 comparison and bounded N6 parent-layer probe; no N6 target spectrum and no N8 run",
    "N4_path_enumerator"=>Dict("complete_paths"=>pathmeta.attempts,
                               "nonzero_paths"=>pathmeta.nonzero,
                               "target_rank"=>pathmeta.target_rank,
                               "construction_seconds"=>pathmeta.construction_seconds),
    "N4_parent"=>Dict("complete"=>parent4.complete,"singlet_rank"=>parent4.singlet_rank,
                      "target_rank"=>parent4.target_rank,"wall_seconds"=>parent4.wall_seconds,
                      "rss_high_water_bytes"=>Int(parent4.rss_bytes),
                      "layers"=>[report_layer(z) for z in parent4.layers],
                      "validation_checks"=>check4.checks,
                      "H_action_seconds"=>check4.H_action_seconds,
                      "validation_seconds"=>check4.validation_seconds,
                      "energies"=>check4.energies),
    "N6_parent"=>Dict("complete"=>parent6.complete,"reason"=>parent6.reason,
                      "wall_seconds"=>parent6.wall_seconds,
                      "rss_high_water_bytes"=>Int(parent6.rss_bytes),
                      "layers"=>[report_layer(z) for z in parent6.layers]),
    "budget"=>Dict("N6_max_seconds"=>60.0,"N6_max_live_entries"=>1_400_000,
                   "N6_max_candidate_entries"=>200_000,
                   "N6_max_candidates_per_layer"=>5_000))
path=joinpath(@__DIR__,"parent_probe.toml")
open(path,"w") do io
    TOML.print(io,report;sorted=true)
end
println("wrote $path")
