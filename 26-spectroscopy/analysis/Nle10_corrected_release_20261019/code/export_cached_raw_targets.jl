# Export existing small overlap caches only; no eigenvectors/operators are loaded.
# Usage: julia export_cached_raw_targets.jl FULLQ_ROOT CONFIG_INPUT_ROOT OUT_ROOT NCSV
using Serialization, SHA, TOML
length(ARGS)==4 || error("usage FULLQ_ROOT CONFIG_INPUT_ROOT OUT_ROOT NCSV")
fq,cfgroot,outroot=abspath.(ARGS[1:3]); ns=parse.(Int,split(ARGS[4],','))
function checked(p)
    f=joinpath(p,"payload.jls"); expected=strip(read(joinpath(p,"sha256.txt"),String))
    open(io->bytes2hex(sha256(io)),f)==expected || error("SHA mismatch: $p")
    open(deserialize,f)
end
for N in ns
    cfg=TOML.parsefile(joinpath(cfgroot,"N$N","coverage_run.toml"));run=cfg["run"]["out"]
    od=joinpath(outroot,"N$N");mkpath(od);qcache=Dict{String,Any}();tcache=Dict{Tuple{String,Int},Any}();count=0
    out=joinpath(od,"raw_targets.csv");tmp=out*".partial"
    open(tmp,"w") do io
        println(io,"N,sector,insertion,rank,X_label,Z_raw_index,Z_raw_energy,Z_raw_C2,me_1,me_2,identity_overlap,source_raw_window_sha,source_projection_sha,target_window_sha,target_projection_sha,basis_sha,edge_sha256")
        for name in sort(readdir(joinpath(fq,"N$N","edges")))
            endswith(name,".ckpt") || continue
            ep=joinpath(fq,"N$N","edges",name);e=checked(ep);id=e.identity
            id.profile=="full_saved_KK_Q_sources_no_tail_drop_v1" || error("wrong cache profile")
            np=id.insertion=="gamma2" ? 1 : 2
            length(e.overlaps)==np || error("wrong part count")
            sector=String(id.sector);rank=Int(id.rank);labels=id.source_labels
            target=get!(tcache,(sector,rank)) do
                tp=joinpath(run,"kk","projections",sector*"_L$rank.ckpt")
                strip(read(joinpath(tp,"sha256.txt"),String))==id.target_projection_sha || error("target projection SHA mismatch")
                t=checked(tp);t.source_sha==id.target_sha || error("target raw-window SHA mismatch");t
            end
            all(M->size(M)==size(e.overlaps[1]) && all(isfinite,M),e.overlaps) || error("bad edge")
            size(e.overlaps[1],2)==length(labels) || error("source order mismatch")
            qs=get!(qcache,sector) do
                pp=joinpath(run,"kk","projections",sector*"_L0.ckpt")
                strip(read(joinpath(pp,"sha256.txt"),String))==id.source_projection_sha || error("projection identity mismatch")
                p=checked(pp);p.source_sha==id.source_raw_window_sha || error("raw-source identity mismatch")
                d=Dict{String,Vector{Float64}}()
                chs=last(only(filter(t->abs(t[1]-.25)<1e-12,p.threshold_channels)))
                for ch in chs
                    ch.Q===nothing && continue
                    for j in axes(ch.Q,2)
                        v=zeros(length(p.source_E));v[ch.source_ids]=ch.Q[:,j]
                        d["kk_C2_$(round(Int,ch.C2))_m$j"]=v
                    end
                end
                d
            end
            edge_sha=strip(read(joinpath(ep,"sha256.txt"),String))
            for (j,label) in enumerate(labels)
                haskey(qs,label) || error("source Q label absent")
                for z in axes(e.overlaps[1],1)
                    identity_overlap=0.0
                    if rank==0
                        id.target_sha==id.source_raw_window_sha || error("rank0 raw basis mismatch")
                        identity_overlap=qs[label][z]
                    end
                    a=e.overlaps[1][z,j];b=np==2 ? e.overlaps[2][z,j] : 0.0
                    println(io,join((N,sector,id.insertion,rank,label,z,target.source_E[z],target.source_C2[z],a,b,identity_overlap,id.source_raw_window_sha,id.source_projection_sha,id.target_sha,id.target_projection_sha,id.basis_sha,edge_sha),','));count+=1
                end
            end
        end
    end
    mv(tmp,out;force=true)
    open(joinpath(od,"export_manifest.toml"),"w") do io
        TOML.print(io,Dict("N"=>N,"rows"=>count,"sha256"=>bytes2hex(sha256(read(out))),"source"=>fq,"run"=>run,
            "profile"=>"existing_fullQ_sources_to_raw_block_targets","new_operator_actions"=>false,"eigenvectors_loaded"=>false))
    end
    println("CACHED_RAW_EXPORT N=$N rows=$count")
end
