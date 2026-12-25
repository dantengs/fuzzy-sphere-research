using Serialization
root=ARGS[1]
for key in ("s0_s0","s1_s1")
    one=open(deserialize,joinpath(root,"components","$(key)_L2_to_L1.ckpt","payload.jls"))
    two=open(deserialize,joinpath(root,"components","$(key)_L2_to_L2.ckpt","payload.jls"))
    source=one.source_energy[findall(x->abs(x-14)<1e-5,one.source_c2)]
    target1=one.target_energy[findall(x->abs(x-14)<1e-5,one.target_c2)]
    target2=two.target_energy[findall(x->abs(x-14)<1e-5,two.target_c2)]
    println("PAIR=$key C2=14 L2_source=",source,
            " L1_target=",target1," L2_target=",target2)
    if length(ARGS)>1
        l3=open(deserialize,joinpath(ARGS[2],"pairs","$key.ckpt","payload.jls"))
        target3=l3.target_energy[findall(x->abs(x-14)<1e-5,l3.target_c2)]
        println("PAIR=$key C2=14 L3_target=",target3,
                " L3_global_frontier=",maximum(l3.target_energy))
    end
end
