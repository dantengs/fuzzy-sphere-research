# Bitwise comparison of a stageB-v2-lean output with a frozen stageB output (53d551 / 3729d7) on the
# common spin range: raw windows L0..KKMAX+1, KK edges and projections L0..KKMAX, CSV rows, controls.
# julia lean_compare.jl REF_DIR NEW_DIR KKMAX [REPORT_TOML]
include(get(ENV,"TCC_SOURCE_FILE","/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"))
using .Tcc, TOML
length(ARGS)>=3 || error("usage: REF_DIR NEW_DIR KKMAX [REPORT_TOML]")
refdir=ARGS[1];newdir=ARGS[2];kkmax=parse(Int,ARGS[3])
report=length(ARGS)>=4 ? ARGS[4] : joinpath(newdir,"lean_compare_report.toml")
bits(a,b)=size(a)==size(b) && all(i->reinterpret(UInt64,Float64(a[i]))==reinterpret(UInt64,Float64(b[i])),eachindex(a,b))
results=Dict{String,Any}();fails=String[]
function rec(name,ok;note="")
    results[name]=ok ? "identical" : "DIFFERENT"*(isempty(note) ? "" : " ($note)")
    println("LEAN_COMPARE $name ",results[name]);flush(stdout)
    ok || push!(fails,name)
end
ld(d,p)=Tcc._checked_load(joinpath(d,p))

for L in 0:kkmax+1
    p="windows/L$L.ckpt";a=ld(refdir,p);b=ld(newdir,p)
    rec("window_L$(L)_energy",bits(a.energy,b.energy))
    rec("window_L$(L)_colsha",a.colsha==b.colsha;note="$(length(a.colsha)) vs $(length(b.colsha)) columns")
    rec("window_L$(L)_c2_rh_rc",bits(a.c2,b.c2) && bits(a.rh,b.rh) && bits(a.rc,b.rc))
    rec("window_L$(L)_pseg_frontier_margin",a.pseg==b.pseg && bits([a.frontier,a.independent_min_margin,a.parity_residual],[b.frontier,b.independent_min_margin,b.parity_residual]))
    a=nothing;b=nothing;GC.gc()
end
for li in 0:kkmax, lf in (li==0 ? [1] : [li-1,li,li+1])
    p="kk/edges/L$(li)_L$(lf).ckpt";a=ld(refdir,p);b=ld(newdir,p)
    ok=length(a.overlaps)==length(b.overlaps) && all(bits(x,y) for (x,y) in zip(a.overlaps,b.overlaps))
    rec("kk_edge_L$(li)_L$(lf)",ok && bits(a.image_gram,b.image_gram) && bits(a.source_E,b.source_E) && bits(a.target_E,b.target_E) &&
        bits([a.energy_atol,a.target_frontier],[b.energy_atol,b.target_frontier]))
end
for li in 0:kkmax
    a=ld(refdir,"kk/L$li.ckpt");b=ld(newdir,"kk/L$li.ckpt")
    ok=length(a.modes)==length(b.modes) && a.vacuum_raw_factor==b.vacuum_raw_factor
    ok=ok && all(x.label==y.label && x.P==y.P && x.coverage==y.coverage && bits([x.energy,x.sigmaE,x.K2],[y.energy,y.sigmaE,y.K2]) && bits(x.coeff,y.coeff)
                 for (x,y) in zip(a.modes,b.modes))
    rec("kk_projection_L$li",ok;note="$(length(a.modes)) vs $(length(b.modes)) modes")
end
function csvrows(path,lcol,skip)
    L=readlines(path);hdr=split(L[1],',');rows=String[]
    for line in L[2:end]
        isempty(line) && continue
        f=split(line[2:end-1],"\",\"")
        parse(Int,f[lcol])<=kkmax || continue
        push!(rows,join((f[i] for i in eachindex(f) if !(hdr[i] in skip)),"|"))
    end
    rows
end
for (file,lcol,skip) in (("kk_coverage.csv",2,String[]),("projected_catalog.csv",3,["source_sha"]),("xy_blocks_raw.csv",4,String[]))
    a=csvrows(joinpath(refdir,file),lcol,skip);b=csvrows(joinpath(newdir,file),lcol,skip)
    rec("csv_$(file)",a==b;note="$(length(a)) vs $(length(b)) rows")
end
if isfile(joinpath(refdir,"raw_current_control.toml"))
    a=TOML.parsefile(joinpath(refdir,"raw_current_control.toml"));b=TOML.parsefile(joinpath(newdir,"raw_current_control.toml"))
    rec("raw_current_control",all(a[k]==b[k] for k in ("old_abs_ME","new_abs_ME","current_P","current_Delta","new_phi_energy","new_current_energy")))
end
results["status"]=isempty(fails) ? "LEAN_COMPARE_PASS" : "LEAN_COMPARE_FAIL"
results["reference"]=refdir;results["lean"]=newdir;results["kk_lmax"]=kkmax
open(io->TOML.print(io,results),report,"w")
println(results["status"]," failures=",length(fails))
isempty(fails) || exit(1)
