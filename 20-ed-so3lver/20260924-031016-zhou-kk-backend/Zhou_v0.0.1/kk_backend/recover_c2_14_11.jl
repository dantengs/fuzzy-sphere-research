#!/usr/bin/env julia

# Source stays the frozen 610-state k32 L2 eigensystem. Only the (1,1),L2
# target is expanded to k48 to certify the global lowering energy frontier.
# Usage: julia --project=PINNED_FUZZIFIED recover_c2_14_11.jl SPECTRUM SCALAR_KK SPIN2_PARTIAL L3_PROJECTED L2_SELECTION_TSV OUTPUT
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

function frontier(root,key,source_max)
    block=joinpath(root,"blocks",key)
    ip=joinpath(block,"eig.ckpt","index.jls")
    strip(read(joinpath(block,"eig.ckpt","index.sha256.txt"),String))==sha(ip) ||
        error("Index SHA changed $key")
    idx=open(deserialize,ip)
    result=checked_checkpoint(joinpath(block,"result_h.ckpt"))
    E=sort(idx.energy)
    length(E)==length(result.rows) &&
        maximum(abs,E-sort([r.energy for r in result.rows]))<1e-9 ||
        error("Index/result energies differ $key")
    f=E[end];gap=E[end]-E[end-1]
    max_h=maximum(r.rh for r in result.rows)
    max_c2=maximum(r.rc for r in result.rows)
    idx.meta.run.nm==10 && idx.meta.run.g==0.9437 &&
        length(E)>=idx.meta.run.nev && f>source_max+1e-8 && gap>1e-8 &&
        max_h<=1e-6 && max_c2<=1e-6 ||
        error("Global lowest-spectrum frontier not closed $key")
    (frontier=f,last_internal_gap=gap,requested_nev=idx.meta.run.nev,
     returned=length(E),max_h=max_h,max_c2=max_c2,
     eig_index_sha=sha(ip),result_sha=sha(joinpath(block,"result_h.ckpt","payload.jls")),
     runner_sha=idx.meta.run.runner_sha,package_sha=idx.meta.run.package_sha)
end

function selected_new_target(path,source_meta,source_max)
    lines=readlines(path)
    names=("pair","root","nev","eig_payload_sha256","result_h_payload_sha256",
           "segment_payload_sha256","dim","state_count","max_h_residual",
           "max_c2_residual","guard_status")
    Tuple(split(first(lines),'\t'))==names || error("Wrong extended L2 selection schema")
    rows=[split(line,'\t';keepempty=true) for line in lines[2:end]]
    selected=only(filter(row->row[1]=="s1_s1",rows))
    data=Dict(names .=> selected)
    data["guard_status"]=="PASS" && data["segment_payload_sha256"]==SEGMENT_SHA ||
        error("Extended L2 target guard/segment mismatch")
    root=normpath(data["root"])
    startswith(root,"/nfs/work/researcher/Zhou_v0.0.3_kk_l2_s11_20260924/checkpoints/") ||
        error("Extended L2 root outside isolated target workspace")
    sha(joinpath(root,"segment_spaces.ckpt","payload.jls"))==SEGMENT_SHA ||
        error("Extended target basis differs from frozen source")
    block=joinpath(root,"blocks","s1_s1_L2")
    eigpath=joinpath(block,"eig.ckpt","payload.jls")
    resultpath=joinpath(block,"result_h.ckpt","payload.jls")
    sha(eigpath)==data["eig_payload_sha256"] &&
        sha(resultpath)==data["result_h_payload_sha256"] ||
        error("Selected extended L2 payload SHA mismatch")
    eig=checked_checkpoint(dirname(eigpath))
    result=checked_checkpoint(dirname(resultpath))
    eig.meta.run==result.meta.run || error("Extended L2 eig/result metadata differ")
    for field in (:nm,:g,:source_sha,:package_sha,:runner_sha,:helper_sha,
                  :c2_phase_sha,:julia_version,:element_type,:issymmetric)
        getproperty(eig.meta.run,field)==getproperty(source_meta,field) ||
            error("Extended L2 physical fingerprint differs $field")
    end
    win=state_window(eig,result)
    eig.dim==parse(Int,data["dim"]) &&
        length(win.E)==parse(Int,data["state_count"]) &&
        eig.meta.run.nev==parse(Int,data["nev"]) ||
        error("Extended L2 dimension/count mismatch")
    max_h=maximum(r.rh for r in result.rows)
    max_c2=maximum(r.rc for r in result.rows)
    max_h<=parse(Float64,data["max_h_residual"])+1e-12 &&
        max_c2<=parse(Float64,data["max_c2_residual"])+1e-12 ||
        error("Extended L2 residual differs from selection")
    E=sort(win.E)
    f=E[end];gap=E[end]-E[end-1]
    f>source_max+1e-8 && gap>1e-8 || error("Extended L2 global frontier not above source")
    (window=win,dim=eig.dim,root=root,eig_sha=data["eig_payload_sha256"],
     result_sha=data["result_h_payload_sha256"],
     frontier=(frontier=f,last_internal_gap=gap,requested_nev=eig.meta.run.nev,
               returned=length(E),max_h=max_h,max_c2=max_c2,
               eig_sha=data["eig_payload_sha256"],
               result_sha=data["result_h_payload_sha256"],
               selection_sha=sha(path)))
end

function main(args=ARGS)
    length(args)==6 || error("usage: recover_c2_14_11.jl SPECTRUM SCALAR_KK SPIN2_PARTIAL L3_PROJECTED L2_SELECTION_TSV OUTPUT")
    root,scalar_root,partial_root,l3_root,index_path,out=abspath.(args)
    mkpath(out)
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    partial=checked_checkpoint(joinpath(partial_root,"summary.ckpt"))
    scalar.N==partial.N==10 && scalar.generator_coefficients==partial.generator_coefficients ||
        error("Wrong generator calibration")
    ch=only(filter(x->x.c2==14,partial.channels[(1,1)]))
    ch.status=="no_closed_saved_energy_window" || error("Unexpected old gap status")
    one=checked_checkpoint(joinpath(partial_root,"components","s1_s1_L2_to_L1.ckpt"))
    two=checked_checkpoint(joinpath(partial_root,"components","s1_s1_L2_to_L2.ckpt"))
    l3=checked_checkpoint(joinpath(l3_root,"pairs","s1_s1.ckpt"))
    one.source_eig_sha==two.source_eig_sha==l3.source_eig_sha ||
        error("Mixed original L2 source eigenvectors")
    source_ids=findall(i->abs(one.source_c2[i]-14)<1e-5,eachindex(one.source_c2))
    length(source_ids)==2 || error("Expected two original C2=14 source states")
    source_E=one.source_energy[source_ids]
    source_max=maximum(source_E)
    f1=frontier(root,"s1_s1_L1",source_max)
    old_source_eig=checked_checkpoint(joinpath(root,"blocks","s1_s1_L2","eig.ckpt"))
    old_source_result=checked_checkpoint(joinpath(root,"blocks","s1_s1_L2","result_h.ckpt"))
    old_source_eig.meta.run==old_source_result.meta.run || error("Old source metadata mismatch")
    old_source=state_window(old_source_eig,old_source_result)
    old_source_eig.dim==length(old_source.V[:,1]) &&
        sha(joinpath(root,"blocks","s1_s1_L2","eig.ckpt","payload.jls"))==one.source_eig_sha ||
        error("Old frozen source SHA/basis mismatch")
    target=selected_new_target(index_path,old_source_eig.meta.run,source_max)
    l3E=sort(l3.target_energy)
    f3=(frontier=l3E[end],last_internal_gap=l3E[end]-l3E[end-1],
        returned=length(l3E),max_h=l3.target_max_h,max_c2=l3.target_max_c2,
        eig_sha=l3.target_eig_sha,selection_row_sha=l3.selection_row_sha)
    f3.frontier>source_max+1e-8 && f3.last_internal_gap>1e-8 &&
        f3.max_h<=1e-6 && f3.max_c2<=1e-6 ||
        error("L3 global frontier not closed")
    ids1=findall(i->abs(one.target_c2[i]-14)<1e-5,eachindex(one.target_c2))
    ids2=findall(i->abs(target.window.rows[i].c2-14)<1e-5,
                 eachindex(target.window.rows))
    ids3=findall(i->abs(l3.target_c2[i]-14)<1e-5 &&
                    l3.target_energy[i]<source_max-1e-10,
                 eachindex(l3.target_c2))
    isempty(ids1) && error("Missing original L1 C2=14 lower target")
    isempty(ids2) && error("Missing extended L2 C2=14 target")
    isempty(ids3) || error("L3 C2=14 lowering target exists; cannot certify zero")
    segpath=joinpath(root,"segment_spaces.ckpt","payload.jls")
    sha(segpath)==SEGMENT_SHA || error("Original segment checkpoint changed")
    seg=checked_checkpoint(dirname(segpath)).spaces
    source_space=BuildCompSpace([seg[2],seg[2]],[20,0,0],4)
    target_space=BuildCompSpace([seg[2],seg[2]],[20,0,0],4)
    source_space.dim==old_source_eig.dim==target_space.dim==target.dim ||
        error("Extended L2 basis dimension differs")
    candidates=generator_candidates(10)
    ops=(BuildCompOperator(source_space,target_space,candidates.density_squared,2),
         BuildCompOperator(source_space,target_space,candidates.symplectic_pair_squared,2))
    overlaps=[zeros(Float64,length(ids2),length(source_ids)) for _ in 1:2]
    for (col,j) in enumerate(source_ids)
        for p in 1:2
            image=ops[p]*old_source.V[:,j]
            for (row,i) in enumerate(ids2)
                overlaps[p][row,col]=dot(target.window.V[:,i],image)
            end
        end
    end
    # Same source and basis, but the new L2 target eigenvectors can have
    # arbitrary signs or rotations inside degeneracies. Compare K†K on the
    # old common energy window, which is invariant under such rotations.
    old_ids=findall(i->abs(two.target_c2[i]-14)<1e-5,eachindex(two.target_c2))
    matched=Int[]
    for i in old_ids
        j=argmin(abs.(target.window.E[ids2].-two.target_energy[i]))
        abs(target.window.E[ids2[j]]-two.target_energy[i])<1e-8 ||
            error("Old L2 target missing from extended lowest spectrum")
        push!(matched,j)
    end
    c=scalar.generator_coefficients
    K2new_common=(c[1]*overlaps[1][matched,:]+c[2]*overlaps[2][matched,:]).*
        [target.window.E[ids2[i]]<source_E[j]-1e-10 for i in matched,j in eachindex(source_E)]
    K2old=(c[1]*two.overlap_density[old_ids,source_ids]+c[2]*two.overlap_pair[old_ids,source_ids]).*
        [two.target_energy[i]<source_E[j]-1e-10 for i in old_ids,j in eachindex(source_E)]
    maximum(abs,K2new_common'*K2new_common-K2old'*K2old)<1e-8 ||
        error("Extended L2 target does not reproduce old common-window K†K")
    K1=(c[1]*one.overlap_density[ids1,source_ids]+c[2]*one.overlap_pair[ids1,source_ids]).*
       [one.target_energy[i]<source_E[j]-1e-10 for i in ids1,j in eachindex(source_E)]
    K2=(c[1]*overlaps[1]+c[2]*overlaps[2]).*
       [target.window.E[ids2[i]]<source_E[j]-1e-10 for i in eachindex(ids2),j in eachindex(source_E)]
    matrix=Matrix(Symmetric((3/5)*(K1'*K1)+K2'*K2))
    F=eigen(Symmetric(matrix));values=real.(F.values)
    minimum(values)>=-1e-8 || error("Negative C2=14 recovered K²")
    count_low=count(<=(0.25),values)
    projected=nothing
    if count_low>0
        Q=F.vectors[:,1:count_low];H=Diagonal(source_E)
        D=eigen(Hermitian(Q'*H*Q));V=Q*D.vectors
        projected=(energies=D.values,coefficients=V,
                   H_residuals=[norm(H*view(V,:,j)-D.values[j]*view(V,:,j))
                                for j in eachindex(D.values)])
    end
    value=(schema="zhou-kk-c2-14-global-frontier-v1",N=10,a=1,b=1,c2=14,
           source_ids=source_ids,source_energy=source_E,
           source_eig_sha=one.source_eig_sha,generator_coefficients=c,
           target1_ids=ids1,target2_ids=ids2,target3_lower_ids=ids3,
           target1_energy=one.target_energy[ids1],
           target2_energy=target.window.E[ids2],
           L1_frontier=f1,L2_frontier=target.frontier,L3_frontier=f3,
           L3_zero_certified_by_global_lowest_spectrum=true,
           k2_matrix=matrix,k2_values=values,projected=projected,
           old_common_L2_K2_difference=maximum(abs,K2new_common'*K2new_common-K2old'*K2old),
           scalar_summary_sha=sha(joinpath(scalar_root,"summary.ckpt","payload.jls")),
           partial_summary_sha=sha(joinpath(partial_root,"summary.ckpt","payload.jls")),
           L3_pair_sha=sha(joinpath(l3_root,"pairs","s1_s1.ckpt","payload.jls")),
           L2_selection_sha=sha(index_path),L2_target_eig_sha=target.eig_sha)
    save_checkpoint(joinpath(out,"s1_s1.ckpt"),value)
    println("PASS C2=14 s1_s1 global_frontiers=",
            (f1.frontier,target.frontier.frontier,f3.frontier),
            " L3_lowering_zero=true K²=",values,
            " old_L2_common_window_error=",value.old_common_L2_K2_difference)
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
