using Serialization
root=ARGS[1]
name=length(ARGS)>1 && ARGS[2]=="full" ? "summary.ckpt" : "summary_s0_s0.ckpt"
s=open(deserialize,joinpath(root,name,"payload.jls"))
println("schema=",s.schema," pairs=",length(s.channels),
        " lower_bound=",s.lower_bound,
        " weights_available=",s.weights_available,
        " missing_target_l=",s.missing_target_l,
        " missing_weight=",s.missing_weight)
for (pair,channels) in sort(collect(s.channels);by=first)
    println("PAIR=",pair," C2_groups=",length(channels))
    for ch in channels
        print("  C2=",ch.c2," status=",ch.status,
              " source_count=",ch.source_count,
              " missing_saved_target_l=",ch.missing_target_l,
              " missing_L3=",ch.missing_L3)
        if ch.result!==nothing
            values=ch.result.k2_partial_values
            print(" partial_K2=",values,
                  " min_partial_K2=",minimum(values),
                  " all_states_excluded_at_0p25=",minimum(values)>0.25,
                  " closure_margin=",ch.result.closure_margin,
                  " target_capture_min=",ch.result.target_capture_fraction_min,
                  " missing_window_norm2_max=",ch.result.missing_window_norm2_max)
        end
        println()
    end
end
