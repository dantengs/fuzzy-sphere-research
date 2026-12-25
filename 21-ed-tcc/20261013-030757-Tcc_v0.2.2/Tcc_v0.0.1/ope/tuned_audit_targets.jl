using FuzzifiED,Serialization,SHA,LinearAlgebra,TOML
include(joinpath(@__DIR__,"KKProjection.jl"))
include(joinpath(@__DIR__,"tuned_source_views.jl"))
using .KKProjection
import .TunedSourceViews
sha(p)=open(io->bytes2hex(sha256(io)),p)
function main(args=ARGS)
    length(args)==2||error("usage: tuned_audit_targets.jl SOURCE_K24_ROOT TARGET_K24_OR_K40_ROOT")
    source,target=abspath.(args)
    meta=checked_checkpoint(joinpath(source,"run.ckpt")).meta;N=meta.nm
    TunedSourceViews.validate_run(source,N)
    targetmeta=checked_checkpoint(joinpath(target,"run.ckpt")).meta
    TunedSourceViews.physical_match(meta,targetmeta)
    TunedSourceViews.validate_basis(source,meta;load_spaces=false)
    sha(joinpath(source,"segment_spaces.ckpt","payload.jls"))==sha(joinpath(target,"segment_spaces.ckpt","payload.jls"))||error("Target uses different legacy coordinates")
    expected12=Dict((0,0,0)=>10806640,(0,0,1)=>32155445,(0,0,2)=>53036905,
        (0,0,3)=>72944177,(0,1,0)=>18626026,(0,1,1)=>55612834,(0,1,2)=>91573232)
    src=Dict{Tuple{Int,Int,Int},Any}()
    for k in ((0,0,0),(0,0,1),(0,0,2),(0,1,1))
        src[k]=TunedSourceViews.small_window(TunedSourceViews.load_window(source,k...,meta;source=true));GC.gc(true)
    end
    checks=Dict{String,Any}[];allguard=true
    for (a,b,l) in sort(collect(keys(expected12)))
        k=(a,b,l);w=TunedSourceViews.load_window(target,a,b,l,meta)
        N==12&&w.dim!=expected12[k]&&error("Physical basis dimension mismatch")
        sources=if (a,b)==(0,1)
            [src[(0,1,1)]]
        else
            [src[(0,0,li)] for li in 0:2 if (li==0&&l==1)||(li>0&&abs(li-l)<=1)]
        end
        source_max=maximum(maximum(s.E) for s in sources)
        padding=max(1e-8,10*(maximum(s.max_h for s in sources)+w.max_h))
        margin=(a,b)==(0,0) ? 1e-8 : 0.
        guard=w.view_complete||maximum(w.E)>source_max+padding+margin
        allguard &= guard
        push!(checks,Dict("block"=>"s$(a)_s$(b)_L$(l)","dim"=>w.dim,"states"=>length(w.E),
            "H_residual"=>w.max_h,"C2_residual"=>w.max_c2,"energy_ceiling"=>maximum(w.E),
            "required_source_max"=>source_max,"required_ceiling"=>source_max+padding+margin,
            "residual_padding"=>padding,"source_margin"=>margin,"terminal_gap"=>w.terminal_gap,
            "complete_finite_Hilbert_space"=>w.view_complete,"global_guard"=>guard,"eig_sha"=>w.sha))
        w=nothing;GC.gc(true)
    end
    data=Dict("schema"=>"tuned-target-audit-v1","N"=>N,"g"=>meta.g,
        "status"=>allguard ? "PASS" : "WINDOW_EXTENSION_NEEDED","checks"=>checks,
        "source_run_sha"=>sha(joinpath(source,"run.ckpt","payload.jls")),"target_run_sha"=>sha(joinpath(target,"run.ckpt","payload.jls")),
        "profile_sha256"=>sha(TunedSourceViews.profile_path()),"source_count"=>sum(length(w.E) for w in values(src)),
        "source_views"=>Dict("s$(a)_s$(b)_L$(l)"=>TunedSourceViews.view_metadata(w) for ((a,b,l),w) in src))
    path=joinpath(target,"target_audit.toml");io=IOBuffer();TOML.print(io,data;sorted=true);text=String(take!(io))
    isfile(path) ? (read(path,String)==text||error("Audit identity changed")) : write(path,text)
    allguard||return 32
    println("TUNED_TARGET_AUDIT_PASS source_count=",data["source_count"]);0
end
function guarded_main(args=ARGS)
    try
        main(args)
    catch e
        text=sprint(showerror,e)
        prefixes=("Source boundary cluster reaches saved frontier; extend spectrum",
                  "Full target terminal boundary needs extension")
        if e isa ErrorException && any(startswith(text,p) for p in prefixes)
            source,target=abspath.(args)
            meta=checked_checkpoint(joinpath(source,"run.ckpt")).meta
            scope=startswith(text,prefixes[1]) ? "source_prefix" : "target_terminal"
            data=Dict("schema"=>"tuned-target-audit-v1","N"=>meta.nm,"g"=>meta.g,
                "status"=>"WINDOW_EXTENSION_NEEDED","window_scope"=>scope,"error"=>text,
                "source_run_sha"=>sha(joinpath(source,"run.ckpt","payload.jls")),
                "target_run_sha"=>sha(joinpath(target,"run.ckpt","payload.jls")))
            path=joinpath(target,"target_audit.toml")
            isfile(path)&&error("Refuse to overwrite a previous audit with a different window failure")
            open(io->TOML.print(io,data;sorted=true),path,"w")
            println("WINDOW_EXTENSION_NEEDED scope=",scope);return 32
        end
        rethrow()
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&exit(guarded_main())
