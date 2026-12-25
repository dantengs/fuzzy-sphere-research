using Serialization
function main(args)
root=args[1]
name=length(args)>1 ? args[2] : "summary.ckpt"
s=open(deserialize,joinpath(root,name,"payload.jls"))
total_dim=0;total_below=0;total_groups=0
for (pair,channels) in sort(collect(s.channels);by=first)
    dim=0;below=0;ready=0;missing=0
    for ch in channels
        if ch.result===nothing
            missing+=1
            println("PAIR=$pair C2=$(ch.c2) status=$(ch.status) no_complete_K2_claim")
            continue
        end
        n=length(ch.result.k2_values)
        k=count(<=(0.25),ch.result.k2_values)
        dim+=n;below+=k;ready+=1
        println("PAIR=$pair C2=$(ch.c2) n=$n modes_below_0p25=$k",
                " closure_margin=$(ch.result.closure_margin)",
                " L3_target_count=$(length(ch.result.target_ids))")
    end
    total_dim+=dim;total_below+=below;total_groups+=ready
    println("PAIR_SUMMARY=$pair comparable_dim=$dim modes_below_0p25=$below",
            " complete_groups=$ready unavailable_groups=$missing")
end
println("TOTAL comparable_dim=$total_dim modes_below_0p25=$total_below",
        " complete_groups=$total_groups")
end
main(ARGS)
