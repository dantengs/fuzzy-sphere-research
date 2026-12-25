#!/usr/bin/env julia

# Certify and compute the two original (0,0),L2,C2=14 source states using
# *global* lowest-spectrum frontiers, not a same-C2 guard eigenstate.
# Usage: julia recover_c2_14_00.jl SPECTRUM SCALAR_KK SPIN2_PARTIAL L3_PROJECTED OUTPUT
using Serialization
using SHA
using LinearAlgebra
include(joinpath(@__DIR__,"KKProjection.jl"))
using .KKProjection
sha(path)=open(io->bytes2hex(sha256(io)),path)

function old_frontier(root,key,source_max)
    block=joinpath(root,"blocks",key)
    ip=joinpath(block,"eig.ckpt","index.jls")
    strip(read(joinpath(block,"eig.ckpt","index.sha256.txt"),String))==sha(ip) ||
        error("Eigensystem index SHA mismatch $key")
    index=open(deserialize,ip)
    result=checked_checkpoint(joinpath(block,"result_h.ckpt"))
    energies=sort(index.energy)
    length(energies)==length(result.rows) &&
        maximum(abs,energies-sort([r.energy for r in result.rows]))<1e-9 ||
        error("Eigensystem/result energies disagree $key")
    index.meta.run.nm==10 && index.meta.run.g==0.9437 &&
        length(energies)>=index.meta.run.nev || error("Wrong global lowest-spectrum identity $key")
    frontier=energies[end]
    gap=energies[end]-energies[end-1]
    max_h=maximum(r.rh for r in result.rows)
    max_c2=maximum(r.rc for r in result.rows)
    frontier>source_max+1e-8 && gap>1e-8 &&
        max_h<=1e-6 && max_c2<=1e-6 ||
        error("Global source-energy frontier is not certified $key")
    (frontier=frontier,last_internal_gap=gap,requested_nev=index.meta.run.nev,
     returned=length(energies),max_h=max_h,max_c2=max_c2,
     eig_index_sha=sha(ip),result_sha=sha(joinpath(block,"result_h.ckpt","payload.jls")),
     runner_sha=index.meta.run.runner_sha,package_sha=index.meta.run.package_sha)
end

function main(args=ARGS)
    length(args)==5 || error("usage: recover_c2_14_00.jl SPECTRUM SCALAR_KK SPIN2_PARTIAL L3_PROJECTED OUTPUT")
    root,scalar_root,partial_root,l3_root,out=abspath.(args)
    mkpath(out)
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    partial=checked_checkpoint(joinpath(partial_root,"summary.ckpt"))
    scalar.N==partial.N==10 && scalar.generator_coefficients==partial.generator_coefficients ||
        error("Wrong N10 generator calibration")
    ch=only(filter(x->x.c2==14,partial.channels[(0,0)]))
    ch.status=="no_closed_saved_energy_window" ||
        error("C2=14 is not the expected original gap")
    one=checked_checkpoint(joinpath(partial_root,"components","s0_s0_L2_to_L1.ckpt"))
    two=checked_checkpoint(joinpath(partial_root,"components","s0_s0_L2_to_L2.ckpt"))
    l3=checked_checkpoint(joinpath(l3_root,"pairs","s0_s0.ckpt"))
    one.source_eig_sha==two.source_eig_sha==l3.source_eig_sha ||
        error("Mixed L2 source eigenvectors")
    source=findall(i->abs(one.source_c2[i]-14)<1e-5,eachindex(one.source_c2))
    length(source)==2 || error("Expected two frozen C2=14 source states")
    Es=one.source_energy[source]
    max_source=maximum(Es)
    f1=old_frontier(root,"s0_s0_L1",max_source)
    f2=old_frontier(root,"s0_s0_L2",max_source)
    l3_energies=sort(l3.target_energy)
    f3=(frontier=l3_energies[end],last_internal_gap=l3_energies[end]-l3_energies[end-1],
        returned=length(l3_energies),max_h=l3.target_max_h,max_c2=l3.target_max_c2,
        eig_sha=l3.target_eig_sha,selection_row_sha=l3.selection_row_sha)
    f3.frontier>max_source+1e-8 && f3.last_internal_gap>1e-8 &&
        f3.max_h<=1e-6 && f3.max_c2<=1e-6 || error("L3 global frontier not closed")
    targets1=findall(i->abs(one.target_c2[i]-14)<1e-5,
                     eachindex(one.target_c2))
    targets2=findall(i->abs(two.target_c2[i]-14)<1e-5,
                     eachindex(two.target_c2))
    targets3=findall(i->abs(l3.target_c2[i]-14)<1e-5 &&
                       l3.target_energy[i]<max_source-1e-10,
                     eachindex(l3.target_c2))
    isempty(targets1) && error("Missing the known C2=14 L1 lower state")
    isempty(targets2) && error("Missing C2=14 L2 target states")
    isempty(targets3) || error("L3 C2=14 lowering target exists; zero is not certified")
    c=scalar.generator_coefficients
    K1=(c[1]*one.overlap_density[targets1,source]+c[2]*one.overlap_pair[targets1,source]).*
       [one.target_energy[i]<one.source_energy[j]-1e-10 for i in targets1,j in source]
    K2=(c[1]*two.overlap_density[targets2,source]+c[2]*two.overlap_pair[targets2,source]).*
       [two.target_energy[i]<two.source_energy[j]-1e-10 for i in targets2,j in source]
    matrix=Matrix(Symmetric((3/5)*(K1'*K1)+K2'*K2))
    F=eigen(Symmetric(matrix))
    values=real.(F.values)
    minimum(values)>=-1e-8 || error("Negative certified C2=14 K²")
    count_low=count(<=(0.25),values)
    projected=nothing
    if count_low>0
        Q=F.vectors[:,1:count_low]
        H=Diagonal(Es)
        D=eigen(Hermitian(Q'*H*Q))
        V=Q*D.vectors
        projected=(energies=D.values,coefficients=V,
                   H_residuals=[norm(H*view(V,:,j)-D.values[j]*view(V,:,j))
                                for j in eachindex(D.values)])
    end
    value=(schema="zhou-kk-c2-14-global-frontier-v1",N=10,a=0,b=0,c2=14,
           source_ids=source,source_energy=Es,
           source_eig_sha=one.source_eig_sha,generator_coefficients=c,
           target1_ids=targets1,target2_ids=targets2,target3_lower_ids=targets3,
           target1_energy=one.target_energy[targets1],
           target2_energy=two.target_energy[targets2],
           L1_frontier=f1,L2_frontier=f2,L3_frontier=f3,
           L3_zero_certified_by_global_lowest_spectrum=true,
           k2_matrix=matrix,k2_values=values,projected=projected,
           scalar_summary_sha=sha(joinpath(scalar_root,"summary.ckpt","payload.jls")),
           partial_summary_sha=sha(joinpath(partial_root,"summary.ckpt","payload.jls")),
           L3_pair_sha=sha(joinpath(l3_root,"pairs","s0_s0.ckpt","payload.jls")))
    save_checkpoint(joinpath(out,"s0_s0.ckpt"),value)
    println("PASS C2=14 s0_s0 global_frontiers=",(f1.frontier,f2.frontier,f3.frontier),
            " L3_lowering_zero=true K²=",values)
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
