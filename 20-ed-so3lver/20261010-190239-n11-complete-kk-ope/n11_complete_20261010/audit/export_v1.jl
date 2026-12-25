#!/usr/bin/env julia
# Read-only, stdlib-only adapter. All output goes to stdout; no remote writes.
using Serialization, SHA
hashfile(p)=open(io->bytes2hex(sha256(io)),p)
const hashes=Dict{String,String}()
function checked(path; deserialize_payload=true)
    p=joinpath(path,"payload.jls"); h=hashfile(p)
    h==strip(read(joinpath(path,"sha256.txt"),String)) || error("SHA mismatch: $path")
    hashes[p]=h
    deserialize_payload ? open(deserialize,p) : h
end
function json(io,x)
    if x===nothing
        print(io,"null")
    elseif x isa Bool
        print(io,x ? "true" : "false")
    elseif x isa AbstractString || x isa Symbol
        print(io,'"')
        for c in string(x)
            c=='"' ? print(io,"\\\"") : c=='\\' ? print(io,"\\\\") : c=='\n' ? print(io,"\\n") : c=='\r' ? print(io,"\\r") : c=='\t' ? print(io,"\\t") : Int(c)<32 ? print(io,"\\u",string(Int(c);base=16,pad=4)) : print(io,c)
        end
        print(io,'"')
    elseif x isa Real
        isfinite(x) ? print(io,repr(x)) : json(io,string(x))
    elseif x isa NamedTuple || x isa AbstractDict
        print(io,'{')
        for (i,(k,v)) in enumerate(pairs(x)); i>1&&print(io,',');json(io,string(k));print(io,':');json(io,v);end
        print(io,'}')
    elseif x isa AbstractMatrix
        json(io,[collect(x[i,:]) for i in axes(x,1)])
    elseif x isa AbstractArray && ndims(x)==3
        # Gram convention: source index, candidate p, candidate q.
        json(io,[x[:,:,i] for i in axes(x,3)])
    elseif x isa AbstractArray || x isa Tuple
        print(io,'[');for (i,v) in enumerate(x);i>1&&print(io,',');json(io,v);end;print(io,']')
    else
        error("Unsupported export type $(typeof(x))")
    end
end
function main(args)
    length(args)==6 || error("usage: export_v1.jl N SPECTRUM SCALAR SPIN1 BACKEND PACKAGE")
    N=parse(Int,args[1]);spectrum,scalar,spin1,backend,pkg=args[2:6]
    s=checked(joinpath(scalar,"summary.ckpt"));v=checked(joinpath(spin1,"summary.ckpt"))
    s.N==v.N==N || error("N identity mismatch")
    runsha=checked(joinpath(spectrum,"run.ckpt");deserialize_payload=false)
    basissha=checked(joinpath(spectrum,"segment_spaces.ckpt");deserialize_payload=false)
    blocks=Any[];edges=Any[]
    for a in 0:2,b in a:2
        for l in 0:2
            key="s$(a)_s$(b)_L$(l)";base=joinpath(spectrum,"blocks",key)
            eigsha=checked(joinpath(base,"eig.ckpt");deserialize_payload=false)
            d=checked(joinpath(base,"result_h.ckpt"))
            push!(blocks,(key=key,a=a,b=b,L=l,eig_sha=eigsha,diagnostics=d))
        end
        key="s$(a)_s$(b)"
        p=checked(joinpath(scalar,"pairs",key*".ckpt"))
        push!(edges,(source_L=0,target_L=1,data=p))
        for l in 0:2
            c=checked(joinpath(spin1,"components","$(key)_L1_to_L$(l).ckpt"))
            push!(edges,(source_L=1,target_L=l,data=c))
        end
    end
    sources=Dict{String,String}()
    for f in ("KKProjection.jl","ZhouGenerator.jl","run_zhou_kk.jl","run_zhou_spin1_kk.jl")
        sources[f]=hashfile(joinpath(backend,f))
    end
    for f in ("comp_operator.jl","seg_operator.jl")
        sources[f]=hashfile(joinpath(pkg,"src","so3lver","core",f))
    end
    sources["raw_spectrum_h.tsv"]=hashfile(joinpath(spectrum,"raw_spectrum_h.tsv"))
    json(stdout,(schema="historical-kk-v1-export-v1",N=N,spectrum_root=spectrum,
        scalar_summary=s,spin1_summary=v,blocks=blocks,edges=edges,
        checkpoint_sha256=hashes,source_sha256=sources,
        eigenvector_orthogonality="not_remeasured; Job2946 prior spectrum audit prerequisite",
        run_payload_sha256=runsha,basis_payload_sha256=basissha,
        exporter_sha256=get(ENV,"AUDIT_EXPORTER_SHA","stdin_unpinned")))
    println()
end
main(ARGS)
