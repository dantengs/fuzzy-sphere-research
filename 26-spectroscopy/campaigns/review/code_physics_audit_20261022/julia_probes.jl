# Tiny standard-library probes only. No spectrum solves and no production writes.
using LinearAlgebra, Serialization, SHA, TOML
const SRC = "/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src"
include(joinpath(SRC,"version.jl"))
include_string(Main, join(readlines(joinpath(SRC,"runner.jl"))[1:25], "\n"), "runner_checkpoint_functions.jl")
include(joinpath(SRC,"ope3.jl"))
include(joinpath(SRC,"digest.jl"))
include(joinpath(SRC,"pipeline.jl"))

function probes()
    # The actual immutable checkpoint writer is called by both Stage B KK loops
    # without an existing-checkpoint branch.
    mktempdir() do dir
        p=joinpath(dir,"edge.ckpt")
        _atomic_save(p,(x=1,))
        try
            _atomic_save(p,(x=1,))
            error("expected existing checkpoint rejection")
        catch err
            occursin("refusing to overwrite",sprint(showerror,err)) || rethrow()
            println("RESTART_BUG_CONFIRMED ",sprint(showerror,err))
        end
        # This identity is the exact schema used by _ope3_half!: no g or eig SHA.
        old_ident=(tag="half_gamma2_0",src="same_segment|L0|6",tgt="same_segment|L0|6",version=OPE3_VERSION)
        _atomic_save(joinpath(dir,"edges","half.ckpt"),(identity=old_ident,overlaps=[fill(11.,1,1)]))
        # Rebuilt eig vectors / terms cannot affect the cache-hit path.
        e=_ope3_edge(dir,"half",nothing,nothing,nothing,nothing,nothing,0,
            (V=fill(-3.,1,1),),[1],(V=fill(7.,1,1),),old_ident;workers=1,image_bytes=1e6)
        @assert only(e.overlaps[1])==11.
        println("HALF_STALE_EDGE_CONFIRMED cached=",only(e.overlaps[1]))
        # Content at a referenced basis path changes, while all stage digests stay fixed.
        basis=joinpath(dir,"basis.ckpt");write(basis,"old")
        c=Dict{String,Any}("N"=>5,"g"=>1.,"blocks"=>[[0,0,0]],"segment_checkpoint"=>basis)
        before=Dict(s=>_stage_digest(c,s) for s in STAGES)
        write(basis,"new")
        @assert all(before[s]==_stage_digest(c,s) for s in STAGES)
        println("STAGE_UPSTREAM_CONTENT_IGNORED_CONFIRMED")
        run=joinpath(dir,"run");mkpath(joinpath(run,"blocks"));mkpath(joinpath(run,"kk"))
        write(joinpath(run,"blocks","upstream_window.txt"),"old upstream")
        write(joinpath(run,"kk","projection.txt"),"old projection")
        cfg=Dict("run"=>Dict("N"=>5,"g"=>1.,"out"=>run,"stages"=>["kk"]),
            "spectrum"=>Dict("residency"=>"all"))
        cc=pipeline_config(cfg)
        m=Dict("stages"=>Dict("kk"=>Dict("status"=>"done","stage_digest"=>_stage_digest(cc,"kk"),
            "outputs_digest"=>_stage_inventory(run,"kk").digest)))
        open(io->TOML.print(io,m),joinpath(run,"manifest.toml"),"w")
        write(joinpath(run,"blocks","upstream_window.txt"),"CHANGED upstream")
        rerun=run_pipeline(cfg)
        @assert read(joinpath(run,"kk","projection.txt"),String)=="old projection"
        @assert rerun["stages"]["kk"]["status"]=="done"
        println("PIPELINE_STALE_DOWNSTREAM_SKIP_CONFIRMED")
    end
    files=vcat([joinpath(SRC,f) for f in ("ope3.jl","ope.jl","parity.jl","model.jl","ZhouGenerator.jl","so5_c2_density_phase.jl","pipeline.jl")],
        ["/nfs/work/researcher/Tcc_XY_Missing_20261017/code/xy_full_sources.jl",
         "/nfs/work/researcher/Tcc_XY_Missing_20261017/code/xy_half_extend.jl",
         "/nfs/work/researcher/Tcc_XY_Missing_20261017/resource_changes/N11_L4raw_KK3_256c_20261020/xy_half_resume.jl"])
    for p in files
        ex=Meta.parseall(read(p,String))
        # parseall represents syntax errors as :error / :incomplete nodes.
        function valid(x)
            x isa Expr || return true
            x.head in (:error,:incomplete) && return false
            all(valid,x.args)
        end
        @assert valid(ex) p
    end
    println("JULIA_PARSE_PASS files=",length(files))
end
probes()
