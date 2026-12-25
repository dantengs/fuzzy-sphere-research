using Serialization
root=ARGS[1]
s=open(deserialize,joinpath(root,"summary.ckpt","payload.jls"))
println("pair\tC2\tselected_L2_source_count\tselected_L2_Emax\tcurrent_L1_L2_common_target_ceiling\trequested_L3_same_C2_guard_energy\tstatus")
for (pair,channels) in sort(collect(s.channels);by=first)
    a,b=pair;key="s$(a)_s$(b)"
    comp=open(deserialize,joinpath(root,"components",
        "$(key)_L2_to_L1.ckpt","payload.jls"))
    for ch in channels
        if ch.status=="partial_lower_bound_only"
            emax=maximum(comp.source_energy[ch.source_ids])
            ceiling=ch.result.target_ceiling
            guard=max(ceiling+0.1,emax+0.1)
            println("$key\t$(ch.c2)\t$(length(ch.source_ids))\t$emax\t$ceiling\t$guard\tneeds_L3_same_C2")
        else
            println("$key\t$(ch.c2)\t0\tNA\tNA\tNA\t$(ch.status)_not_fixed_by_L3_alone")
        end
    end
end
