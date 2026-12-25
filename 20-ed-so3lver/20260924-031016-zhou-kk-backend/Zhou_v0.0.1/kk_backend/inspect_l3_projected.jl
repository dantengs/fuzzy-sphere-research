using Serialization
root=ARGS[1]
name=length(ARGS)>1 ? ARGS[2] : "summary_s0_s0.ckpt"
s=open(deserialize,joinpath(root,name,"payload.jls"))
println("schema=",s.schema," pairs=",length(s.channels)," coeff=",s.generator_coefficients)
for (pair,channels) in sort(collect(s.channels);by=first)
    println("PAIR=",pair," C2_groups=",length(channels))
    for ch in channels
        print("  C2=",ch.c2," status=",ch.status)
        if ch.result!==nothing
            r=ch.result
            print(" source_count=",ch.source_count," K2=",r.k2_values,
                  " old_partial=",r.prior_partial_values,
                  " closure_margin=",r.closure_margin,
                  " L3_capture_min=",r.L3_capture_min,
                  " L3_missing_window_norm2_max=",r.L3_missing_window_norm2_max,
                  " L3_target_count=",length(r.target_ids))
        end
        println()
    end
end
