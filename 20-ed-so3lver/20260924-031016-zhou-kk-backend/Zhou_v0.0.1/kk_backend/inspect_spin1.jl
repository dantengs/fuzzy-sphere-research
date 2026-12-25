using Serialization
root=ARGS[1]
file=length(ARGS)>1 && ARGS[2]=="full" ? "summary.ckpt" : "summary_s0_s0.ckpt"
s=open(deserialize,joinpath(root,file,"payload.jls"))
println("schema=",s.schema," pairs=",length(s.channels),
        " coefficients=",s.generator_coefficients," weights=",s.weights)
for (pair,channels) in sort(collect(s.channels);by=first)
    println("PAIR=",pair," C2_groups=",length(channels))
    for ch in channels
        print("  C2=",ch.c2," status=",ch.status," source_count=",ch.source_count,
              " missing_target_l=",ch.missing_target_l)
        if ch.result!==nothing
            print(" K2=",ch.result.k2_values,
                  " missing_window_norm2_max=",ch.result.missing_window_norm2_max,
                  " min_target_capture=",ch.result.target_capture_fraction_min)
        end
        println()
    end
end
