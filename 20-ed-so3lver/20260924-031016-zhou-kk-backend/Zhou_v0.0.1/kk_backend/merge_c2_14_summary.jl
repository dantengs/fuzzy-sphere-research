#!/usr/bin/env julia
using SHA
include(joinpath(@__DIR__,"KKProjection.jl"))
using .KKProjection
sha(path)=open(io->bytes2hex(sha256(io)),path)

function main(args=ARGS)
    length(args)==4 || error("usage: merge_c2_14_summary.jl L3_PROJECTED_ROOT C2_14_ROOT SCALAR_KK_ROOT OUTPUT_ROOT")
    old_root,recovery_root,scalar_root,out=abspath.(args)
    mkpath(out)
    old=checked_checkpoint(joinpath(old_root,"summary.ckpt"))
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    old.schema=="zhou-kk-spin2-l3-energy-projected-v1" && old.N==10 &&
        old.generator_coefficients==scalar.generator_coefficients ||
        error("Wrong original six-pair L2 projection")
    channels=Dict{Tuple{Int,Int},Any}()
    for (key,rows) in old.channels
        channels[key]=copy(rows)
    end
    recovery_sha=Dict{Tuple{Int,Int},String}()
    for (a,b) in ((0,0),(1,1))
        key="s$(a)_s$(b)"
        path=joinpath(recovery_root,"$key.ckpt","payload.jls")
        r=checked_checkpoint(dirname(path))
        r.schema=="zhou-kk-c2-14-global-frontier-v1" && r.N==10 &&
            r.a==a && r.b==b && r.c2==14 &&
            r.generator_coefficients==scalar.generator_coefficients &&
            r.L3_zero_certified_by_global_lowest_spectrum===true ||
            error("Invalid C2=14 recovery identity $key")
        size(r.k2_matrix)==(2,2) && length(r.k2_values)==2 ||
            error("Wrong two-source recovery shape")
        i=findfirst(x->x.c2==14,channels[(a,b)])
        i===nothing && error("Missing old C2=14 diagnostics $key")
        channels[(a,b)][i].status=="existing_L1_L2_window_unavailable" ||
            error("Recovery would overwrite an existing projected C2=14 result")
        channels[(a,b)][i]=(c2=14,status="three_target_global_frontier_certified",
                             source_count=2,result=r)
        recovery_sha[(a,b)]=sha(path)
    end
    final=(schema="zhou-kk-spin2-complete-global-frontier-v1",N=10,
           source_l=2,target_l=(1,2,3),weights=(3/5,1.0,7/5),
           generator_coefficients=scalar.generator_coefficients,
           base_six_pair_summary_sha=sha(joinpath(old_root,"summary.ckpt","payload.jls")),
           recovery_pair_sha=recovery_sha,channels=channels,
           source_scope="original frozen 610-state N10 L2 source eigenvectors only",
           target_scope="original L1/L2 and selected L3 targets; C2=14 s1_s1 L2 target alone extended to k48",
           energy_contract="strict Et<Es lowering; global lowest :SR frontier and H/C2/gap gates for C2=14",
           representation_limit="Casimir C2 matching alone may alias distinct high SO5 irreps")
    save_checkpoint(joinpath(out,"summary.ckpt"),final)
    println("SAVED COMPLETE L2 KK SUMMARY $(joinpath(out,"summary.ckpt"))")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
