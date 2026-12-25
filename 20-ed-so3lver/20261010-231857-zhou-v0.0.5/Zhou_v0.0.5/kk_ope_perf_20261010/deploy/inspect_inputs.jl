using Serialization
for n in (8,10)
    root=joinpath("/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/inputs","N"*string(n))
    value=open(deserialize,joinpath(root,"run.ckpt","payload.jls"))
    println(n," ",value.meta)
end
