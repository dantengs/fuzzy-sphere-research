# Read only small OPE checkpoint payloads; never load physical eigenvectors.
using Serialization, SHA
for N in 5:10
    root="/nfs/work/researcher/Tcc_XY_Missing_20261017/stageB/half/N$N/edges"
    p=joinpath(root,"half_gamma2_L0.ckpt")
    f=joinpath(p,"payload.jls")
    want=strip(read(joinpath(p,"sha256.txt"),String))
    @assert open(io->bytes2hex(sha256(io)),f)==want
    e=open(deserialize,f)
    println("N=",N," gamma2_L0 saved_shape=",size(e.overlaps[1]),
        " image_gram=",haskey(e,:image_gram),
        " image_gram_shape=",size(e.image_gram),
        " payload_bytes=",filesize(f))
    println("N=",N," edge_names=",join(sort(readdir(root)),","))
end
