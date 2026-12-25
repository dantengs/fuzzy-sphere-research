#!/usr/bin/env julia
# Basis construction only: do not add a solver, operator matrix, or reuse path.
include(joinpath(@__DIR__,"basis_contract_20260906_v3.jl"))
using .N10HeavyBasisContract20260906V3
using FuzzifiED, LinearAlgebra, SHA
const PLAN="/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/plans_v6/nm10/shard_plan.csv"
const MEMBERSHIP="/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/plans_v6/nm10/physical_multiplet_membership.csv"
const GENERATOR="/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/generator_n10_compat_20260905_v8"
function options(args)
 d=Dict("mode"=>"","task"=>"","outdir"=>"","fingerprint"=>"")
 for a in args; p=split(a[3:end],'=';limit=2); startswith(a,"--") && length(p)==2 && haskey(d,p[1]) || error("invalid option"); d[p[1]]=p[2]; end
 d["mode"] in ("build","verify") && parse(Int,d["task"])==TASK_ID && !isempty(d["outdir"]) || error("only task 3 build/verify")
 d["mode"]=="build" || !isempty(d["fingerprint"]) || error("fingerprint required"); return d
end
qnd(n)=[GetNeQNDiag(4n),GetLz2QNDiag(n,4),GetFlavQNDiag(n,4,Dict(1=>1,3=>-1)),GetFlavQNDiag(n,4,Dict(2=>1,4=>-1),2)]
qnf(n)=[GetParityQNOffd(n,4,[3,4,1,2],Dict(1=>-1,2=>-1)),GetFlavPermQNOffd(n,4,[[1,3]],Dict(1=>-1)),GetFlavPermQNOffd(n,4,[[2,4]],Dict(2=>-1)),GetFlavPermQNOffd(n,4,[2,1,4,3]),GetRotyQNOffd(n,4)]
function row_for_task()
 isfile(PLAN)&&!islink(PLAN)&&isfile(MEMBERSHIP)&&!islink(MEMBERSHIP)&&isdir(GENERATOR)&&!islink(GENERATOR) || error("fixed input invalid")
 h=Symbol.(split(first(readlines(PLAN)),',')); rows=[NamedTuple{Tuple(h)}(Tuple(split(x,','))) for x in readlines(PLAN)[2:end]]; r=filter(x->x.shard_id==SHARD_ID,rows)
 length(r)==1 && only(r).nm=="10" || error("wrong task/shard"); x=only(r); return (parse(Int,x.particle_hole),parse(Int,x.cartan_x1),parse(Int,x.cartan_x2),parse(Int,x.exchange_x))
end
function _write_array!(ctx,name,a; expected=nothing)
 a isa Array && isbitstype(eltype(a)) || error("un-auditable $name storage/type: $(typeof(a))")
 (expected===nothing || eltype(a)===expected) || error("unexpected $name element type")
 SHA.update!(ctx,codeunits("$name|$(eltype(a))|$(join(size(a),'x'))|"))
 # All accepted elements are isbits. reinterpret is a zero-copy byte view;
 # SHA consumes it incrementally, so no basis-sized serialization is made.
 bytes=reshape(reinterpret(UInt8, vec(a)), :)
 SHA.update!(ctx,bytes)
end
function digest(b,labels)
 required=(:cfs,:dim,:szz,:cfgr,:cffac,:grel,:grsz)
 all(name->hasproperty(b,name),required) || error("FuzzifiED Basis field contract changed")
 hasproperty(b.cfs,:conf) && hasproperty(b.cfs,:ncf) || error("FuzzifiED Confs field contract changed")
 ctx=SHA.sha256_ctx(); SHA.update!(ctx,codeunits("active-coordinate-tree-v3|labels=$(join(labels,','))|dim=$(b.dim)|szz=$(b.szz)|ncf=$(b.cfs.ncf)|"))
 _write_array!(ctx,"cfs.conf",b.cfs.conf); _write_array!(ctx,"cfgr",b.cfgr;expected=Int64)
 _write_array!(ctx,"cffac",b.cffac;expected=ComplexF64); _write_array!(ctx,"grel",b.grel;expected=Int64); _write_array!(ctx,"grsz",b.grsz;expected=Int64)
 bytes2hex(SHA.digest!(ctx))
end
function records()
 VERSION==v"1.10.12" && Base.pkgversion(FuzzifiED)==v"1.3.0" && Threads.nthreads()==1 && BLAS.get_num_threads()==1 || error("runtime mismatch")
 FuzzifiED.ElementType=Float64; FuzzifiED.NumThreads=48; c=Confs(40,[20,0,0,0],qnd(10);num_th=48,disp_std=false); base=row_for_task()
 rs=[begin labels=(base...,ry); b=Basis(c,collect(labels),qnf(10)); (labels=labels,dim=b.dim,sha=digest(b,labels)) end for ry in (-1,1)]
 Set(x.dim for x in rs)==EXPECTED_DIMS || error("dimension mismatch"); rs
end
function writefp(path,rs)
 ispath(path)&&error("overwrite"); open(path,"w") do io
 println(io,"key\\tvalue"); println(io,"schema\\t",SCHEMA); println(io,"task_id\\t",TASK_ID); println(io,"shard_id\\t",SHARD_ID); println(io,"e0\\t",repr(E0)); println(io,"coordinate_digest_definition\\tlittle_endian_zero_copy_bytes_cfs_conf_cfgr_cffac_grel_grsz_v3"); println(io,"plan_sha256\\t",sha256_file(PLAN)); println(io,"membership_sha256\\t",sha256_file(MEMBERSHIP)); println(io,"fuzzified_version\\t",Base.pkgversion(FuzzifiED))
 for r in rs; println(io,"basis\\t",join(r.labels,','),"\\t",r.dim,"\\t",r.sha); end
 end
end
function main()
 o=options(ARGS); root=checked_root(ENV["DQCP_V3_ROOT"]); out=checked_child(root,o["outdir"]); cg=require_cgroup(); rs=records(); fp=joinpath(out,"basis_fingerprint.tsv")
 if o["mode"]=="build"; isdir(out)&&isempty(readdir(out))||error("new writer root"); writefp(fp,rs); write(joinpath(out,"runtime_metadata.tsv"),"julia_threads\\t1\\nblas_threads\\t1\\nfuzzified_threads\\t48\\ncgroup\\t$cg\\n"); write(joinpath(out,"WORKER_COMPLETE"),SCHEMA*"\\n")
 else expected=checked_child(root,o["fingerprint"]); isfile(expected)&&!islink(expected)||error("bad fingerprint"); temp=joinpath(out,"independent_reverify.tsv"); writefp(temp,rs); read(temp,String)==read(expected,String)||error("stable scientific identity/digest mismatch"); write(joinpath(out,"INDEPENDENT_REVERIFY_PASS"),SCHEMA*"\\n") end
end
main()
