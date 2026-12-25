using TOML, LinearAlgebra
include("highest.jl")
using .SO5HighestFock

result=build_highest_target(6;max_seconds=120.0,max_rss_bytes=4*1024^3,
                            max_live_entries=2_000_000,max_stage_entries=400_000,
                            max_candidate_entries=120_000,max_candidates_per_layer=5_000,
                            diagnostic=true,purify=false)
events=result.diagnostic_entries
headers=(:event,:layer,:source_J,:parent_index,:ell,:target_K,
         :candidate_index,:accepted_index,:source_M,:kind,:stage_covariance,
         :highest_raising,:rank_residual,:before,:after_first,:after_second,
         :after_prune,:accepted)
open(joinpath(@__DIR__,"onset_diagnostic.csv"),"w") do io
    println(io,join(string.(headers),","))
    for e in events
        println(io,join((getproperty(e,h) for h in headers),","))
    end
end

asdict(e)=Dict(string(k)=>getproperty(e,k) for k in headers)
first_parent=findfirst(e->e.event=="parent" && e.stage_covariance>2e-8,events)
first_raw=findfirst(e->e.event=="child" && e.before>2e-8,events)
first_first=findfirst(e->e.event=="child" && e.after_first>2e-8,events)
first_second=findfirst(e->e.event=="child" && e.after_second>2e-8,events)
first_pruned=findfirst(e->e.event=="child" && e.after_prune>2e-8,events)
failing_basis=findfirst(e->e.event=="child" && e.layer==4 && e.target_K==4 &&
                           e.accepted_index==50,events)
function maximum_field(layer,field)
    maximum((getproperty(e,field) for e in events if e.event=="child" &&
             e.layer==layer && e.accepted && isfinite(getproperty(e,field)));
             init=0.0)
end
report=Dict("complete"=>result.complete,"reason"=>result.reason,
            "event_count"=>length(events),
            "first_parent_covariance_over_gate"=>first_parent===nothing ? Dict() : asdict(events[first_parent]),
            "first_raw_candidate_over_gate"=>first_raw===nothing ? Dict() : asdict(events[first_raw]),
            "first_after_first_pass_over_gate"=>first_first===nothing ? Dict() : asdict(events[first_first]),
            "first_after_second_pass_over_gate"=>first_second===nothing ? Dict() : asdict(events[first_second]),
            "first_after_pruning_over_gate"=>first_pruned===nothing ? Dict() : asdict(events[first_pruned]),
            "failing_basis_channel"=>failing_basis===nothing ? Dict() : asdict(events[failing_basis]),
            "p3_max_accepted_before"=>maximum_field(3,:before),
            "p3_max_accepted_after_second"=>maximum_field(3,:after_second),
            "p4_max_accepted_before"=>maximum_field(4,:before),
            "p4_max_accepted_after_second"=>maximum_field(4,:after_second))
open(joinpath(@__DIR__,"onset_diagnostic.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println((result.reason,first_parent,first_raw,first_first,first_second,
         first_pruned,failing_basis))
