# Export only small KK projections; do not load eigenvectors or apply operators.
# ARGS: production-root, output-root, comma-separated sizes.
using Serialization,SHA,TOML,LinearAlgebra
length(ARGS)==3 || error("production-root output-root sizes")
B,OUT=abspath.(ARGS[1:2]);ns=parse.(Int,split(ARGS[3],','))
function ck(p)
    f=joinpath(p,"payload.jls");s=strip(read(joinpath(p,"sha256.txt"),String))
    open(io->bytes2hex(sha256(io)),f)==s || error("SHA mismatch $p")
    open(deserialize,f)
end
csv(s)=occursin(',',string(s)) ? "\""*replace(string(s),'"'=>"\"\"")*"\"" : string(s)
for N in ns
    run=N<=10 ? joinpath(B,"results/supp_v027_20261016/N$N") : joinpath(B,"results/supp_v0116_20261012/N$N")
    od=joinpath(OUT,"N$N");mkpath(od);nr=0;nm=0
    raw=joinpath(od,"raw_kk_diagnostics.csv");modes=joinpath(od,"projected_modes.csv")
    open(raw,"w") do ri
        open(modes,"w") do mi
            println(ri,"N,sector,L,C2,raw_index,raw_energy,threshold,guarded,status,missing_L,raw_K2,lowK_weight,best_mode,best_mode_weight,best_mode_energy,best_mode_sigmaE,best_mode_K2,projection_sha,source_sha")
            println(mi,"N,sector,L,C2,mode,threshold,energy,sigmaE,K2,dominant_raw_index,dominant_weight,guarded_source_count,status,missing_L,projection_sha,source_sha")
            for name in sort(readdir(joinpath(run,"kk/projections")))
                endswith(name,".ckpt") || continue
                path=joinpath(run,"kk/projections",name);p=ck(path);psha=strip(read(joinpath(path,"sha256.txt"),String))
                sector="s$(p.a)_s$(p.b)";L=p.L
                sourcepath=joinpath(run,"blocks",sector*"_L$L","eig.ckpt","sha256.txt")
                if !isfile(sourcepath);sourcepath=joinpath(run,"targets",sector*"_L$L.ckpt","sha256.txt");end
                strip(read(sourcepath,String))==p.source_sha || error("projection/raw source mismatch")
                for (threshold,channels) in p.threshold_channels
                    for ch in channels
                        ids=collect(ch.source_ids);miss=join(ch.missing_L,';')
                        if ch.Q!==nothing
                            size(ch.Q,1)==length(ids) || error("Q source dimension")
                            ks=diag(ch.Q'*ch.K2*ch.Q)
                            for j in axes(ch.Q,2)
                                i=argmax(abs2.(ch.Q[:,j]));w=abs2(ch.Q[i,j])
                                println(mi,join(csv.((N,sector,L,ch.C2,j,threshold,ch.energies[j],ch.energy_mixing_residual[j],ks[j],ids[i],w,length(ids),ch.status,miss,psha,p.source_sha)),','));nm+=1
                            end
                        end
                        for (i,rawid) in enumerate(ids)
                            q=ch.Q===nothing ? Float64[] : abs2.(ch.Q[i,:]);j=isempty(q) ? 0 : argmax(q)
                            w=isempty(q) ? 0.0 : sum(q)
                            rk=ch.K2===nothing ? NaN : ch.K2[i,i]
                            vals=(N,sector,L,ch.C2,rawid,p.source_E[rawid],threshold,true,ch.status,miss,rk,w,j,
                                j==0 ? 0.0 : q[j],j==0 ? NaN : ch.energies[j],j==0 ? NaN : ch.energy_mixing_residual[j],
                                j==0 ? NaN : dot(ch.Q[:,j],ch.K2*ch.Q[:,j]),psha,p.source_sha)
                            println(ri,join(csv.(vals),','));nr+=1
                        end
                        for rawid in ch.excluded_ids
                            println(ri,join(csv.((N,sector,L,ch.C2,rawid,p.source_E[rawid],threshold,false,ch.status,miss,NaN,NaN,0,NaN,NaN,NaN,NaN,psha,p.source_sha)),','));nr+=1
                        end
                    end
                end
            end
        end
    end
    open(joinpath(od,"export_manifest.toml"),"w") do io
        TOML.print(io,Dict("N"=>N,"run"=>run,"raw_rows"=>nr,"mode_rows"=>nm,
            "raw_sha256"=>bytes2hex(sha256(read(raw))),"modes_sha256"=>bytes2hex(sha256(read(modes))),
            "new_generator_actions"=>false,"eigenvectors_loaded"=>false))
    end
    println("KK_SMALL_EXPORT N=$N raw=$nr modes=$nm")
end
