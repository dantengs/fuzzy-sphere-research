# Tolerance comparison of a stageB-v2-lean output with a frozen stageB output (53d551 / 3729d7) on the
# common spin range: raw windows L0..KKMAX+1, KK edges and projections L0..KKMAX, CSV rows, controls.
# julia lean_compare.jl REF_DIR NEW_DIR KKMAX [REPORT_TOML]
#
# v2 (2026-10-28).  Bitwise identity is not a valid cross-process criterion: the frozen script itself
# differs from its own rerun at ~1e-14 in the energies (jobs 5817/5818), and eigenvector signs are
# arbitrary.  Every check is therefore gauge-invariant or gauge-covariant:
#  * windows: energies, C2, PH labels, frontier/margin within tolerance; same span, block by block over
#    degenerate clusters (singular values of A_g' B_g = 1);
#  * KK edges: M_new = U_t' M_ref U_s with U = A'B the ref->new window rotation;
#  * KK projections: labels/P/coverage exact, energies/sigmaE/K2 within tolerance, physical mode
#    vectors span-equal per degenerate group;
#  * xy_blocks_raw.csv: all non-me columns exact or within tolerance; me_1, me_2 equal up to one
#    overall sign per state (solved, zero conflicts required) and the same sign for both parts of a
#    row; same-state diagonal rows (rank 0, X == Z) without any sign change;
#  * projected_catalog.csv (source_sha excluded), kk_coverage.csv, phi-J control.
# The OPE sign rules of the 10-22 audit (signed Z_S, signed diagonal CG, me_1 + (-1)^l me_2) are applied
# downstream in blindpd >= v0.3.1; stageB writes raw components only (CHANGES_lean_v2.md §5b).
include(get(ENV,"TCC_SOURCE_FILE","/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"))
using .Tcc, TOML, LinearAlgebra
length(ARGS)>=3 || error("usage: REF_DIR NEW_DIR KKMAX [REPORT_TOML]")
refdir=ARGS[1];newdir=ARGS[2];kkmax=parse(Int,ARGS[3])
report=length(ARGS)>=4 ? ARGS[4] : joinpath(newdir,"lean_compare_report.toml")

# Tolerances.  Frozen-vs-frozen noise (5817, N8): energy 9e-14, Delta 1.2e-12, |me| rel 1.4e-9.
const TOL_E=1e-10        # relative, energies / Delta / frontier
const TOL_C2=1e-8        # absolute, C2 eigenvalues, sigmaE, K2
const TOL_SPAN=1e-8      # 1 - singular value of a basis overlap
const TOL_DEG=1e-7       # energy gap that defines a degenerate cluster (as ph_resolve!)
const TOL_ME_REL=1e-8    # matrix elements, relative
const TOL_ME_ABS=1e-10   # matrix elements, absolute floor (relative to the largest |me| / |M|)

results=Dict{String,Any}();fails=String[]
function rec(name,ok;note="")
    results[name]=(ok ? "pass" : "FAIL")*(isempty(note) ? "" : " ($note)")
    println("LEAN_COMPARE $name ",results[name]);flush(stdout)
    ok || push!(fails,name)
end
ld(d,p)=Tcc._checked_load(joinpath(d,p))
relclose(a,b,t)=size(a)==size(b) && all(abs(x-y)<=t*max(1,abs(x)) for (x,y) in zip(a,b))
absclose(a,b,t)=size(a)==size(b) && all(abs(x-y)<=t for (x,y) in zip(a,b))
maxabs(a,b)=size(a)==size(b) && !isempty(a) ? maximum(abs.(a.-b)) : 0.0
"""Consecutive index groups of a sorted spectrum whose neighbours lie within TOL_DEG."""
function clusters(E)
    g=Vector{Int}[];for i in eachindex(E)
        isempty(g) || E[i]-E[last(last(g))]>TOL_DEG ? push!(g,[i]) : push!(last(g),i)
    end;g
end
spanerr(O)=isempty(O) ? 0.0 : maximum(abs.(1 .- svdvals(O)))

# ---- raw windows; U[L] = A_L' B_L maps reference coordinates to new coordinates
U=Dict{Int,Matrix{Float64}}();win=Dict{Int,Any}()
for L in 0:kkmax+1
    p="windows/L$L.ckpt";a=ld(refdir,p);b=ld(newdir,p)
    same=length(a.energy)==length(b.energy)
    rec("window_L$(L)_energy",same && relclose(a.energy,b.energy,TOL_E);note="$(length(a.energy)) vs $(length(b.energy)) states, max $(maxabs(a.energy,b.energy))")
    rec("window_L$(L)_c2",same && absclose(a.c2,b.c2,TOL_C2);note="max $(maxabs(a.c2,b.c2))")
    rec("window_L$(L)_pseg",a.pseg==b.pseg)
    rec("window_L$(L)_frontier_margin",relclose([a.frontier,a.independent_min_margin],[b.frontier,b.independent_min_margin],TOL_E) &&
        max(maximum(b.rh),maximum(b.rc),b.parity_residual)<=max(10*max(maximum(a.rh),maximum(a.rc),a.parity_residual),1e-8);
        note="frontier $(a.frontier)/$(b.frontier) margin $(a.independent_min_margin)/$(b.independent_min_margin)")
    if same
        O=a.vectors'*b.vectors
        err=maximum((spanerr(O[g,g]) for g in clusters(a.energy));init=0.0)
        rec("window_L$(L)_span",err<=TOL_SPAN && spanerr(O)<=TOL_SPAN;note="cluster span error $err")
        U[L]=O
    else
        rec("window_L$(L)_span",false;note="window sizes differ")
    end
    win[L]=(energy=a.energy,c2=a.c2)
    a=nothing;b=nothing;GC.gc()
end

"""Window indices of the KK source subset (energy and C2 stored on the edge, in window order)."""
function source_ids(L,sE,sC)
    w=win[L];ids=Int[];i=1
    for (e,c) in zip(sE,sC)
        while i<=length(w.energy) && !(abs(w.energy[i]-e)<=TOL_E*max(1,abs(e)) && abs(w.c2[i]-c)<1e-5); i+=1; end
        i<=length(w.energy) || error("KK source state E=$e C2=$c not found in window L$L")
        push!(ids,i);i+=1
    end
    ids
end

# ---- KK edges: overlaps[p][target, source] in raw-window coordinates
for li in 0:kkmax, lf in (li==0 ? [1] : [li-1,li,li+1])
    p="kk/edges/L$(li)_L$(lf).ckpt";a=ld(refdir,p);b=ld(newdir,p)
    ok=length(a.overlaps)==length(b.overlaps) && relclose(a.source_E,b.source_E,TOL_E) && relclose(a.target_E,b.target_E,TOL_E) &&
        absclose(a.source_C2,b.source_C2,TOL_C2) && relclose([a.target_frontier],[b.target_frontier],TOL_E)
    err=0.0
    if ok && haskey(U,li) && haskey(U,lf)
        ia=source_ids(li,a.source_E,a.source_C2)
        Us=U[li][ia,ia];Ut=U[lf]
        spanerr(Us)<=TOL_SPAN || (ok=false)
        for (Ma,Mb) in zip(a.overlaps,b.overlaps)
            size(Ma)==size(Mb) || (ok=false;continue)
            scale=max(1.0,maximum(abs,Ma;init=0.0))
            err=max(err,maximum(abs.(Mb.-Ut'*Ma*Us);init=0.0)/scale)
        end
    else
        ok=false
    end
    rec("kk_edge_L$(li)_L$(lf)",ok && err<=TOL_ME_REL;note="max |M_new - U_t' M_ref U_s| / max|M| = $err")
    a=nothing;b=nothing;GC.gc()
end

# ---- KK projections: physical mode vectors V q compared through U
for li in 0:kkmax
    a=ld(refdir,"kk/L$li.ckpt");b=ld(newdir,"kk/L$li.ckpt")
    ok=length(a.modes)==length(b.modes) && a.vacuum_raw_factor==b.vacuum_raw_factor
    ok=ok && all(x.label==y.label && x.P==y.P && x.pseg==y.pseg && x.c2==y.c2 && x.coverage==y.coverage &&
                 relclose([x.energy],[y.energy],TOL_E) && absclose([x.sigmaE,x.K2],[y.sigmaE,y.K2],TOL_C2) for (x,y) in zip(a.modes,b.modes))
    err=NaN
    if ok && !isempty(a.modes)
        Qa=hcat([m.coeff for m in a.modes]...);Qb=hcat([m.coeff for m in b.modes]...)
        O=Qa'*U[li]*Qb;err=0.0
        keys=[(m.c2,m.P) for m in a.modes]
        for k in unique(keys)
            idx=findall(==(k),keys);E=[a.modes[i].energy for i in idx];o=sortperm(E)
            for g in clusters(E[o]); err=max(err,spanerr(O[idx[o][g],idx[o][g]])); end
        end
        ok=err<=TOL_SPAN
    end
    rec("kk_projection_L$li",ok;note="$(length(a.modes)) vs $(length(b.modes)) modes, mode span error $err")
end

# ---- CSV files
function csvtable(path,lcol)
    L=readlines(path);hdr=String.(split(L[1],','));rows=Vector{Vector{String}}()
    for line in L[2:end]
        isempty(line) && continue
        f=String.(split(line[2:end-1],"\",\""))
        parse(Int,f[lcol])<=kkmax && push!(rows,f)
    end
    hdr,rows
end
isnum(s)=tryparse(Float64,s)!==nothing
"""Row-by-row comparison: columns in `skip` ignored, `me` columns returned for the gauge test,
numeric columns within tolerance, everything else exact."""
function compare_rows(file,lcol;skip=String[],mecols=String[])
    ha,ra=csvtable(joinpath(refdir,file),lcol);hb,rb=csvtable(joinpath(newdir,file),lcol)
    ha==hb && length(ra)==length(rb) || return (false,"header or $(length(ra)) vs $(length(rb)) rows",ha,ra,rb)
    bad=0;worst=0.0
    for (x,y) in zip(ra,rb), (j,h) in enumerate(ha)
        (h in skip || h in mecols) && continue
        if isnum(x[j]) && isnum(y[j])
            u,v=parse(Float64,x[j]),parse(Float64,y[j])
            d=abs(u-v)/max(1,abs(u));worst=max(worst,d)
            d<=TOL_E || (bad+=1)
        else
            x[j]==y[j] || (bad+=1)
        end
    end
    (bad==0,"$(length(ra)) rows, $bad mismatching cells, max rel numeric diff $worst",ha,ra,rb)
end
ok,note,_,_,_=compare_rows("kk_coverage.csv",2);rec("csv_kk_coverage.csv",ok;note)
ok,note,_,_,_=compare_rows("projected_catalog.csv",3;skip=["source_sha"]);rec("csv_projected_catalog.csv",ok;note)
ok,note,hdr,ra,rb=compare_rows("xy_blocks_raw.csv",4;skip=["source_projected_sha","target_projected_sha"],mecols=["me_1","me_2"])
rec("csv_xy_blocks_raw.csv_non_me",ok;note)

"""me_1, me_2 equal up to one overall sign per state.  Nodes: source ("S",X_label), target
("T",rank,Z_label); each row with a determinable sign is an edge carrying s = me_new/me_ref = +-1 (the
same for both parts).  Returns (rows not equal up to sign, gauge conflicts, same-state diagonal flips,
states with relative sign -1, states)."""
function me_gauge(hdr,ra,rb)
    col(h)=findfirst(==(h),hdr)
    c1,c2,cr,cx,cz=col("me_1"),col("me_2"),col("rank"),col("X_label"),col("Z_label")
    mescale=maximum((abs(parse(Float64,r[c])) for r in ra for c in (c1,c2));init=1.0)
    tolme(u)=TOL_ME_REL*abs(u)+TOL_ME_ABS*mescale
    adj=Dict{Any,Vector{Tuple{Any,Int}}}();rowbad=0;diagflip=0
    for (x,y) in zip(ra,rb)
        s=0;bad=false
        for (u,v) in ((parse(Float64,x[c1]),parse(Float64,y[c1])),(parse(Float64,x[c2]),parse(Float64,y[c2])))
            abs(u)<=tolme(u) && abs(v)<=tolme(u) && continue          # both ~0: sign undetermined
            t=abs(u-v)<=tolme(u) ? 1 : abs(u+v)<=tolme(u) ? -1 : 0
            (t==0 || (s!=0 && s!=t)) && (bad=true;break)              # not +-equal, or parts disagree
            s=t
        end
        bad && (rowbad+=1;continue)
        x[cr]=="0" && x[cx]==x[cz] && s==-1 && (diagflip+=1)
        s==0 && continue
        sk=("S",x[cx]);tk=("T",x[cr],x[cz])
        push!(get!(adj,sk,Tuple{Any,Int}[]),(tk,s));push!(get!(adj,tk,Tuple{Any,Int}[]),(sk,s))
    end
    sign=Dict{Any,Int}();conflicts=0
    for start in keys(adj)
        haskey(sign,start) && continue
        sign[start]=1;stack=Any[start]                                # nodes are 2- and 3-tuples
        while !isempty(stack)
            u=pop!(stack)
            for (v,r) in adj[u]
                want=sign[u]*r
                haskey(sign,v) ? (sign[v]==want || (conflicts+=1)) : (sign[v]=want;push!(stack,v))
            end
        end
    end
    rowbad,conflicts÷2,diagflip,count(<(0),values(sign)),length(sign)
end
if length(ra)==length(rb)
    rowbad,conflicts,diagflip,nflip,nstates=me_gauge(hdr,ra,rb)
    rec("csv_xy_blocks_raw.csv_me_gauge",rowbad==0 && conflicts==0 && diagflip==0;
        note="$(length(ra)) rows, $rowbad rows not equal up to sign, $conflicts gauge conflicts, $diagflip same-state diagonal sign flips, $nflip of $nstates states with relative sign -1")
else
    rec("csv_xy_blocks_raw.csv_me_gauge",false;note="row counts differ")
end

if isfile(joinpath(refdir,"raw_current_control.toml"))
    a=TOML.parsefile(joinpath(refdir,"raw_current_control.toml"));b=TOML.parsefile(joinpath(newdir,"raw_current_control.toml"))
    rec("raw_current_control",a["status"]==b["status"]=="pass" && a["current_P"]==b["current_P"] &&
        relclose([a["old_abs_ME"],a["new_abs_ME"]],[b["old_abs_ME"],b["new_abs_ME"]],TOL_ME_REL) &&
        relclose([a["current_Delta"],a["new_phi_energy"],a["new_current_energy"]],[b["current_Delta"],b["new_phi_energy"],b["new_current_energy"]],TOL_E))
end
results["status"]=isempty(fails) ? "LEAN_COMPARE_PASS" : "LEAN_COMPARE_FAIL"
results["reference"]=refdir;results["lean"]=newdir;results["kk_lmax"]=kkmax;results["compare_version"]="v2_tolerance_gauge"
results["tolerances"]=Dict("E_rel"=>TOL_E,"C2_abs"=>TOL_C2,"span"=>TOL_SPAN,"degenerate_gap"=>TOL_DEG,"me_rel"=>TOL_ME_REL,"me_abs_floor"=>TOL_ME_ABS)
open(io->TOML.print(io,results),report,"w")
println(results["status"]," failures=",length(fails))
isempty(fails) || exit(1)
