using Serialization
function main(args)
root=args[1]
name=length(args)>1 && args[2]=="full" ? "summary.ckpt" : "summary_s0_s0.ckpt"
s=open(deserialize,joinpath(root,name,"payload.jls"))
println("schema=",s.schema," pairs=",length(s.channels)," weights=",s.weights)
high=0;low=0;unknown=0
for (pair,channels) in sort(collect(s.channels);by=first)
    println("PAIR=",pair," C2_groups=",length(channels))
    for ch in channels
        if ch.status=="rigorous_saved_source_bracket"
            r=ch.result
            high+=r.guaranteed_high;low+=r.guaranteed_low;unknown+=r.undetermined
            println("  C2=",ch.c2," n=",r.source_count,
                    " guaranteed_high=",r.guaranteed_high,
                    " guaranteed_low=",r.guaranteed_low,
                    " undetermined=",r.undetermined,
                    " lower=",r.lower_values," upper=",r.upper_values,
                    " min_upper_minus_lower=",r.minimum_upper_minus_lower_eigenvalue)
        else
            println("  C2=",ch.c2," status=",ch.status)
        end
    end
end
println("TOTAL guaranteed_high=$high guaranteed_low=$low undetermined=$unknown")
end
main(ARGS)
