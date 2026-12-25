using Serialization
using SHA
root=ARGS[1]
sha(path)=open(io->bytes2hex(sha256(io)),path)
for (a,b) in ((0,0),(1,1))
    pair="s$(a)_s$(b)"
    block2=joinpath(root,"blocks","$(pair)_L2")
    r2=open(deserialize,joinpath(block2,"result_h.ckpt","payload.jls"))
    source14=sort([r.energy for r in r2.rows if abs(r.c2-14)<1e-5])
    emax=maximum(source14)
    println("SOURCE pair=$pair C2=14 energies=$source14 Emax=$emax")
    for l in (1,2)
        block=joinpath(root,"blocks","$(pair)_L$(l)")
        ip=joinpath(block,"eig.ckpt","index.jls")
        strip(read(joinpath(block,"eig.ckpt","index.sha256.txt"),String))==sha(ip) ||
            error("Eigensystem index SHA mismatch")
        index=open(deserialize,ip)
        rp=joinpath(block,"result_h.ckpt","payload.jls")
        strip(read(joinpath(block,"result_h.ckpt","sha256.txt"),String))==sha(rp) ||
            error("Result diagnostics SHA mismatch")
        result=open(deserialize,rp)
        energies=sort(index.energy)
        length(energies)==length(result.rows) || error("Index/result count mismatch")
        frontier=energies[end]
        gap=energies[end]-energies[end-1]
        c2target=sort([r.energy for r in result.rows if abs(r.c2-14)<1e-5])
        max_h=maximum(r.rh for r in result.rows)
        max_c2=maximum(r.rc for r in result.rows)
        println("TARGET pair=$pair L=$l requested_nev=$(index.meta.run.nev)",
                " returned=$(length(energies)) global_frontier=$frontier",
                " last_internal_gap=$gap frontier_minus_source=$(frontier-emax)",
                " C2_14_energies=$c2target max_H=$max_h max_C2=$max_c2")
    end
end
