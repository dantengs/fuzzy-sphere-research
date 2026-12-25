using Serialization
function main(args)
root=args[1]
name=length(args)>1 && args[2]=="full" ? "summary.ckpt" : "summary_s0_s0.ckpt"
s=open(deserialize,joinpath(root,name,"payload.jls"))
total_dim=0;total_excluded=0;total_groups=0
for (pair,channels) in sort(collect(s.channels);by=first)
    dim=0;excluded=0;projected_groups=0;missing=0
    for ch in channels
        if ch.status=="partial_lower_bound_only"
            values=ch.result.k2_partial_values
            n=length(values);low=count(<=(0.25),values)
            dim+=n;excluded+=n-low;projected_groups+=1
            println("PAIR=$pair C2=$(ch.c2) n=$n maximum_possible_low_modes=$low",
                    " guaranteed_excluded_eigenvalues=$(n-low)",
                    " min_target_capture=$(ch.result.target_capture_fraction_min)",
                    " closure_margin=$(ch.result.closure_margin)")
        else
            missing+=1
            println("PAIR=$pair C2=$(ch.c2) status=$(ch.status) no_exclusion_claim")
        end
    end
    total_dim+=dim;total_excluded+=excluded;total_groups+=projected_groups
    println("PAIR_SUMMARY=$pair comparable_dim=$dim guaranteed_excluded=$excluded",
            " available_groups=$projected_groups unavailable_groups=$missing")
end
println("TOTAL comparable_dim=$total_dim guaranteed_excluded=$total_excluded",
        " available_groups=$total_groups missing_L3_positive_term=true")
end
main(ARGS)
