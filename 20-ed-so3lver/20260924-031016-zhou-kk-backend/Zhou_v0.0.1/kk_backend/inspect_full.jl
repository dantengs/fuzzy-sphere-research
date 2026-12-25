#!/usr/bin/env julia
using Serialization
using LinearAlgebra
root=ARGS[1]
result=open(deserialize,joinpath(root,"summary.ckpt","payload.jls"))
println("schema=",result.schema," N=",result.N,
        " pair_count=",length(result.channels),
        " generator_coefficients=",result.generator_coefficients)
println("angular_coverage=",result.angular_coverage)
println("casimir_coverage=",result.casimir_coverage)
for (pair,channels) in sort(collect(result.channels);by=first)
    println("PAIR=",pair," channel_count=",length(channels))
    for ch in channels
        print("  C2=",ch.c2," status=",ch.status,
              " source=",ch.source_count," target=",ch.target_count)
        if ch.status=="projected_saved_window_only"
            print(" below_threshold=",count(<=(0.25),ch.result.k2_values),
                  " kept_max=",ch.result.kept_max,
                  " discarded_min=",ch.result.discarded_min,
                  " closure_margin=",ch.result.closure_margin,
                  " missing_window_norm2_max=",maximum(ch.missing_window_norm2),
                  " k2=",ch.result.k2_values)
        elseif ch.status=="no_mode_below_threshold"
            print(" k2=",ch.k2_values)
        end
        println()
    end
end
