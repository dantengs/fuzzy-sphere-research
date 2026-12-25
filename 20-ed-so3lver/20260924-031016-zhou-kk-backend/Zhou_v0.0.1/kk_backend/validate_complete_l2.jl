#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
include(joinpath(@__DIR__,"KKProjection.jl"))
include(joinpath(@__DIR__,"ZhouGenerator.jl"))
using .KKProjection
using .ZhouGenerator
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
sha(path)=open(io->bytes2hex(sha256(io)),path)
const SEGMENT_SHA="fc8a88df44cc34443fee1c916b000bb087ba989e4d2d2397b73620f7b3731c87"
const RUNNER_SHA="83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const PACKAGE_SHA="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"

function verify_frontier(root,key,source_max)
    block=joinpath(root,"blocks",key)
    ip=joinpath(block,"eig.ckpt","index.jls")
    strip(read(joinpath(block,"eig.ckpt","index.sha256.txt"),String))==sha(ip) ||
        error("Eigensystem index SHA mismatch $key")
    idx=open(deserialize,ip)
    diag=checked_checkpoint(joinpath(block,"result_h.ckpt"))
    E=sort(idx.energy)
    length(E)==length(diag.rows) &&
        maximum(abs,E-sort([r.energy for r in diag.rows]))<1e-9 ||
        error("Index and result energies disagree $key")
    idx.meta.run.runner_sha==RUNNER_SHA && idx.meta.run.package_sha==PACKAGE_SHA &&
        idx.meta.run.nm==10 && idx.meta.run.g==0.9437 &&
        length(E)>=idx.meta.run.nev || error("Wrong global lowest-spectrum identity $key")
    f=E[end];gap=E[end]-E[end-1]
    max_h=maximum(r.rh for r in diag.rows)
    max_c2=maximum(r.rc for r in diag.rows)
    f>source_max+1e-8 && gap>1e-8 &&
        max_h<=1e-6 && max_c2<=1e-6 ||
        error("Global lowest-spectrum energy window not closed $key")
    (frontier=f,gap=gap,max_h=max_h,max_c2=max_c2,
     requested=idx.meta.run.nev,returned=length(E))
end

function extended_target(selection_path,old_meta,source_max)
    names=("pair","root","nev","eig_payload_sha256","result_h_payload_sha256",
           "segment_payload_sha256","dim","state_count","max_h_residual",
           "max_c2_residual","guard_status")
    lines=readlines(selection_path)
    Tuple(split(first(lines),'\t'))==names || error("Wrong L2 target selection schema")
    parts=only(filter(p->p[1]=="s1_s1",
        [split(line,'\t';keepempty=true) for line in lines[2:end]]))
    d=Dict(names .=> parts)
    d["guard_status"]=="PASS" && d["segment_payload_sha256"]==SEGMENT_SHA ||
        error("Extended L2 target selection failed")
    root=normpath(d["root"])
    startswith(root,"/nfs/work/researcher/Zhou_v0.0.3_kk_l2_s11_20260924/checkpoints/") ||
        error("Wrong extended target root")
    sha(joinpath(root,"segment_spaces.ckpt","payload.jls"))==SEGMENT_SHA ||
        error("Extended L2 segment basis mismatch")
    block=joinpath(root,"blocks","s1_s1_L2")
    ep=joinpath(block,"eig.ckpt","payload.jls")
    rp=joinpath(block,"result_h.ckpt","payload.jls")
    sha(ep)==d["eig_payload_sha256"] && sha(rp)==d["result_h_payload_sha256"] ||
        error("Extended target payload SHA mismatch")
    eig=checked_checkpoint(dirname(ep));diag=checked_checkpoint(dirname(rp))
    eig.meta.run==diag.meta.run || error("Extended eig/result metadata differ")
    for field in (:nm,:g,:source_sha,:package_sha,:runner_sha,:helper_sha,
                  :c2_phase_sha,:julia_version,:element_type,:issymmetric)
        getproperty(eig.meta.run,field)==getproperty(old_meta,field) ||
            error("Extended target fingerprint mismatch $field")
    end
    win=state_window(eig,diag)
    eig.dim==parse(Int,d["dim"]) && length(win.E)==parse(Int,d["state_count"]) &&
        eig.meta.run.nev==parse(Int,d["nev"]) ||
        error("Extended target shape/count mismatch")
    maximum(r.rh for r in diag.rows)<=parse(Float64,d["max_h_residual"])+1e-12 &&
        maximum(r.rc for r in diag.rows)<=parse(Float64,d["max_c2_residual"])+1e-12 ||
        error("Extended target residual mismatch")
    E=sort(win.E);f=E[end];gap=E[end]-E[end-1]
    f>source_max+1e-8 && gap>1e-8 || error("Extended L2 frontier not closed")
    (window=win,dim=eig.dim,frontier=f,gap=gap,
     eig_sha=d["eig_payload_sha256"],selection_sha=sha(selection_path))
end

function validate(final_root,old_root,recovery_root,scalar_root,partial_root,
                  spectrum_root,l2_selection)
    src=joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl")
    occursin("eigsolve(fmul, initvec, nst, :SR",read(src,String)) ||
        error("Pinned global lowest-spectrum :SR solver contract changed")
    final=checked_checkpoint(joinpath(final_root,"summary.ckpt"))
    old=checked_checkpoint(joinpath(old_root,"summary.ckpt"))
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    partial=checked_checkpoint(joinpath(partial_root,"summary.ckpt"))
    final.schema=="zhou-kk-spin2-complete-global-frontier-v1" && final.N==10 &&
        final.source_l==2 && final.target_l==(1,2,3) &&
        final.generator_coefficients==scalar.generator_coefficients &&
        final.base_six_pair_summary_sha==sha(joinpath(old_root,"summary.ckpt","payload.jls")) ||
        error("Wrong final K² summary provenance")
    expected=Set((a,b) for a in 0:2 for b in a:2)
    Set(keys(final.channels))==expected || error("Incomplete final pair coverage")
    total_groups=0;total_dim=0;total_low=0
    recovered=Dict{Tuple{Int,Int},Vector{Float64}}()
    segpath=joinpath(spectrum_root,"segment_spaces.ckpt","payload.jls")
    sha(segpath)==SEGMENT_SHA || error("Frozen segment basis changed")
    seg=checked_checkpoint(dirname(segpath)).spaces
    candidates=generator_candidates(10)
    for (a,b) in sort(collect(expected))
        rows=final.channels[(a,b)]
        length(rows)==length(old.channels[(a,b)]) || error("C2 count changed")
        for (r,prior) in zip(rows,old.channels[(a,b)])
            r.c2==prior.c2 || error("C2 row order changed")
            if r.c2!=14 || !((a,b) in ((0,0),(1,1)))
                r==prior || error("Non-C2=14 validated row was modified")
                r.result===nothing && error("Unexpected missing validated C2 result")
            else
                r.status=="three_target_global_frontier_certified" ||
                    error("Missing recovered C2=14 row")
                path=joinpath(recovery_root,"s$(a)_s$(b).ckpt","payload.jls")
                v=checked_checkpoint(dirname(path))
                final.recovery_pair_sha[(a,b)]==sha(path) && r.result==v &&
                    v.schema=="zhou-kk-c2-14-global-frontier-v1" &&
                    v.L3_zero_certified_by_global_lowest_spectrum===true ||
                    error("C2=14 recovery SHA/value mismatch")
                source_max=maximum(v.source_energy)
                f1=verify_frontier(spectrum_root,"s$(a)_s$(b)_L1",source_max)
                if (a,b)==(0,0)
                    f2=verify_frontier(spectrum_root,"s0_s0_L2",source_max)
                    comp1=checked_checkpoint(joinpath(partial_root,"components",
                        "s0_s0_L2_to_L1.ckpt"))
                    comp2=checked_checkpoint(joinpath(partial_root,"components",
                        "s0_s0_L2_to_L2.ckpt"))
                    ids=v.source_ids;c=scalar.generator_coefficients
                    M1=c[1]*comp1.overlap_density[v.target1_ids,ids]+
                       c[2]*comp1.overlap_pair[v.target1_ids,ids]
                    M2=c[1]*comp2.overlap_density[v.target2_ids,ids]+
                       c[2]*comp2.overlap_pair[v.target2_ids,ids]
                    K1=M1.*[comp1.target_energy[i]<v.source_energy[j]-1e-10
                             for i in v.target1_ids,j in eachindex(v.source_energy)]
                    K2=M2.*[comp2.target_energy[i]<v.source_energy[j]-1e-10
                             for i in v.target2_ids,j in eachindex(v.source_energy)]
                    matrix=Matrix(Symmetric((3/5)*(K1'*K1)+K2'*K2))
                    abs(v.L2_frontier.frontier-f2.frontier)<1e-9 ||
                        error("(0,0) L2 frontier receipt mismatch")
                else
                    srcroot=joinpath(spectrum_root,"blocks","s1_s1_L2")
                    eig=checked_checkpoint(joinpath(srcroot,"eig.ckpt"))
                    diag=checked_checkpoint(joinpath(srcroot,"result_h.ckpt"))
                    source=state_window(eig,diag)
                    target=extended_target(l2_selection,eig.meta.run,source_max)
                    v.source_eig_sha==sha(joinpath(srcroot,"eig.ckpt","payload.jls")) &&
                        v.L2_target_eig_sha==target.eig_sha &&
                        v.L2_selection_sha==target.selection_sha ||
                        error("(1,1) old-source/new-target provenance mismatch")
                    S=BuildCompSpace([seg[2],seg[2]],[20,0,0],4)
                    T=BuildCompSpace([seg[2],seg[2]],[20,0,0],4)
                    S.dim==eig.dim==T.dim==target.dim || error("(1,1) target basis changed")
                    ids=v.source_ids;c=scalar.generator_coefficients
                    t2=v.target2_ids
                    O1=BuildCompOperator(S,T,candidates.density_squared,2)
                    O2=BuildCompOperator(S,T,candidates.symplectic_pair_squared,2)
                    M2=zeros(Float64,length(t2),length(ids))
                    for (col,j) in enumerate(ids)
                        image=c[1]*(O1*source.V[:,j])+c[2]*(O2*source.V[:,j])
                        M2[:,col]=target.window.V[:,t2]'*image
                    end
                    K2=M2.*[target.window.E[t2[i]]<v.source_energy[j]-1e-10
                             for i in eachindex(t2),j in eachindex(v.source_energy)]
                    comp1=checked_checkpoint(joinpath(partial_root,"components",
                        "s1_s1_L2_to_L1.ckpt"))
                    M1=c[1]*comp1.overlap_density[v.target1_ids,ids]+
                       c[2]*comp1.overlap_pair[v.target1_ids,ids]
                    K1=M1.*[comp1.target_energy[i]<v.source_energy[j]-1e-10
                             for i in v.target1_ids,j in eachindex(v.source_energy)]
                    matrix=Matrix(Symmetric((3/5)*(K1'*K1)+K2'*K2))
                    abs(v.L2_frontier.frontier-target.frontier)<1e-9 ||
                        error("(1,1) L2 frontier receipt mismatch")
                end
                l3=checked_checkpoint(joinpath(old_root,"pairs","s$(a)_s$(b).ckpt"))
                sorted_l3=sort(l3.target_energy)
                frontier=sorted_l3[end]
                frontier>source_max+1e-8 &&
                    sorted_l3[end]-sorted_l3[end-1]>1e-8 &&
                    l3.target_max_h<=1e-6 && l3.target_max_c2<=1e-6 &&
                    !any(abs(l3.target_c2[i]-14)<1e-5 &&
                         l3.target_energy[i]<source_max-1e-10
                         for i in eachindex(l3.target_energy)) ||
                    error("L3 C2=14 certified zero not supported")
                maximum(abs,matrix-v.k2_matrix)<1e-8 &&
                    maximum(abs,real.(eigvals(Symmetric(matrix)))-v.k2_values)<1e-8 ||
                    error("Recovered C2=14 matrix/eigenvalues differ on independent action")
                minimum(v.k2_values)>=-1e-8 || error("Negative C2=14 K²")
                recovered[(a,b)]=v.k2_values
                println("PASS C2=14 pair=",(a,b)," E_source=",v.source_energy,
                        " frontiers=",(f1.frontier,v.L2_frontier.frontier,frontier),
                        " K²=",v.k2_values)
            end
            vals=r.result.k2_values
            all(isfinite,vals) && minimum(vals)>=-1e-8 ||
                error("Invalid final K² eigenvalues")
            total_groups+=1;total_dim+=length(vals);total_low+=count(<=(0.25),vals)
        end
    end
    maximum(abs,recovered[(0,0)]-recovered[(1,1)])<1e-8 ||
        error("SO5-related C2=14 spectra differ between subgroup components")
    total_groups==24 && total_dim==176 || error("Wrong final C2/window coverage")
    println("PASS COMPLETE L2 KK pairs=6 C2_groups=$total_groups",
            " comparable_dim=$total_dim modes_below_0p25=$total_low",
            " source_scope=original_610_states")
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==7 || error("usage: validate_complete_l2.jl FINAL BASE RECOVERY SCALAR PARTIAL SPECTRUM L2_SELECTION")
    validate(abspath.(ARGS)...)
end
