# One preparation process only. Full Tcc build peak is separate from solve budget.
using LinearAlgebra, TOML
include(joinpath(@__DIR__,"..","src","XNode.jl"))
using .XNode
length(ARGS)==1 || error("usage: julia --project=ENV --threads=T bin/prepare.jl config.toml")
cfg=TOML.parsefile(abspath(ARGS[1]))
source=get(ENV,"TCC_SRC",get(cfg,"tcc_source",""))
isfile(source) || error("set TCC_SRC or config tcc_source to Tcc v0.2.7 src/Tcc.jl")
include(abspath(source))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver
FuzzifiED.SilentStd=true
FuzzifiED.NumThreads=Threads.nthreads()
BLAS.set_num_threads(1)
N=Int(cfg["N"]); a=Int(cfg["sA"]); b=Int(cfg["sB"]); L=Int(cfg["L"])
ranks=Int(cfg["ranks"]); k=Int(cfg["krylovdim"]); nev=Int(cfg["nev"])
N>=2 && 0<=a<=b<=2 && L>=0 || error("unsupported physical block")
nev>0 && k>nev || error("require 0 < nev < krylovdim")
get(cfg,"symmetry_reduced",false) && error("xnode 0.0.2 supports full expanded space only")
output=abspath(cfg["shard_directory"])
ispath(output) && error("choose a new shard_directory")
workers=Int(get(cfg,"workers_per_rank",Threads.nthreads()))
# 3*k is a conservative restart allowance, not a proven RSS upper bound.
slots=3k+2nev+8
budget=round(Int,cfg["rank_memory_gib"]*2.0^30)
reserve=round(Int,get(cfg,"runtime_reserve_gib",2.0)*2.0^30)
headroom=Float64(get(cfg,"payload_fraction",0.8))
0<headroom<=0.85 || error("payload_fraction must be in (0,0.85]")
payload=floor(Int,headroom*budget)-reserve
payload>0 || error("runtime reserve leaves no payload budget")
println("PREPARE full-operator peak is NOT constrained by rank solve budget; N=",N," ranks=",ranks)
flush(stdout)
function prepare()
    basis_provenance=Dict{String,Any}("basis_origin"=>"built_from_N")
    spaces = if haskey(cfg,"segment_spaces")
        loaded=load_segment_spaces(cfg["segment_spaces"])
        loaded.meta.N==N || error("segment checkpoint N differs from configuration")
        basis_provenance["basis_origin"]="checkpoint"
        basis_provenance["basis_checkpoint"]=abspath(cfg["segment_spaces"])
        basis_provenance["basis_sha256"]=loaded.sha
        loaded.spaces
    else
        build_segment_spaces(N)
    end
    ss=[spaces[a+1],spaces[b+1]]
    tpl=hamiltonian_template(N)
    lib=SegLibrary(builder=:tiled,tile_width=Int(get(cfg,"tile_width",64)),workers=Threads.nthreads(),opmat_threads=Threads.nthreads())
    sg,factors=segops_shared!(lib,ss,tpl.template)
    cp=BuildCompSpace(ss,[2N,0,0],2L)
    cp.dim>nev || error("block dimension must exceed nev")
    H=absorb!(set_g!(BuildCompOperator(cp,tpl.template,sg),tpl,Float64(cfg["g"])),factors)
    selected=choose_partition(H;ranks,budgets=fill(payload,ranks),krylov_vectors=slots,workers)
    for candidate in selected.candidates
        println("PLAN mode=",candidate.mode," fits=",candidate.feasible," payload_gib=",[round(r.total_bytes/2.0^30;digits=4) for r in candidate.reports])
    end
    prov=Dict{String,Any}("N"=>N,"g"=>cfg["g"],"sA"=>a,"sB"=>b,"L"=>L,
        "Tcc"=>string(TCC_VERSION),"Tcc_tree_digest"=>tree_digest(dirname(source)),
        "nev"=>nev,"krylovdim"=>k,"rank_budget_bytes"=>budget,"runtime_reserve_bytes"=>reserve,
        "prepare_configuration"=>abspath(ARGS[1]))
    merge!(prov,basis_provenance)
    write_shards(output,H,selected.partition;budgets=fill(payload,ranks),krylov_vectors=slots,workers,provenance=prov)
end
prepare()
println("SHARDS_READY ",output)
