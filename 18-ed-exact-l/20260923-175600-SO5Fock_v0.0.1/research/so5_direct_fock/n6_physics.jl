using TOML, LinearAlgebra
include("highest.jl")
using .SO5HighestFock
const D=SO5HighestFock.D

function main()
started=time();deadline=started+600.0
built=build_highest_target(6;max_seconds=420.0,max_rss_bytes=8*1024^3,
                           max_live_entries=16_000_000,max_stage_entries=1_000_000,
                           max_candidate_entries=300_000,max_candidates_per_layer=5_000,
                           max_projection_entries=500_000,
                           rank_complete_early_stop=true)
report=Dict{String,Any}(
    "build_complete"=>built.complete,"build_reason"=>built.reason,
    "build_seconds"=>built.wall_seconds,"rss_after_build_bytes"=>Int(built.rss_bytes),
    "pre_C_singlet_rank"=>built.singlet_rank,"Cplus_rank"=>built.target_rank,
    "layer_ranks"=>[Dict("layer"=>z.layer,"status"=>z.status,
                         "channels_exhausted"=>z.channels_exhausted,
                         "ranks"=>Dict(string(k)=>v for (k,v) in z.ranks_by_L),
                         "candidates"=>z.candidates,"accepted"=>z.accepted,
                         "character_verified"=>z.character_verified,
                         "ladder_verified"=>z.ladder_verified)
                    for z in built.layers],
    "scope"=>"N6 Ne12 L2 SO5 singlet C+ complete 43-state physics gate at V0=-0.9437")
cert=built.layer_certificate
report["p5_certificate_pass"]=cert!==nothing && cert.certified

if built.complete && built.singlet_rank==78 && built.target_rank==43 &&
   report["p5_certificate_pass"] &&
   all(z->z.character_verified && z.ladder_verified,built.layers)
    basis=built.basis
    root1=((0,1,1.0),(3,2,-1.0));root2=((1,3,1.0),)
    labels_ok=true;max_root1=0.0;max_root2=0.0
    max_raise=0.0;max_C=0.0;max_orth=0.0
    for (i,v) in enumerate(basis)
        max_root1=max(max_root1,D.norm_sparse(SO5HighestFock.root_raw(v,6,root1)))
        max_root2=max(max_root2,D.norm_sparse(SO5HighestFock.root_raw(v,6,root2)))
        max_raise=max(max_raise,D.norm_sparse(D.raising(v,6)))
        c=D.C_action(v,6);D.add_scaled!(c,v,-1.0;trim=false)
        max_C=max(max_C,D.norm_sparse(c))
        max_orth=max(max_orth,abs(D.norm_sparse(v)-1))
        for j in 1:i-1
            max_orth=max(max_orth,abs(D.dot_sparse(v,basis[j])))
        end
        for s in keys(v)
            charges=ntuple(f->sum(Int((s>>(4m+f-1))&UInt64(1)) for m in 0:5),4)
            if count_ones(s)!=12 ||
               sum((2m-5)*count_ones((s>>(4m))&UInt64(15)) for m in 0:5)!=4 ||
               charges[1]!=charges[3] || charges[2]!=charges[4]
                labels_ok=false;break
            end
        end
    end
    prechecks=Dict("Ne12_M2_q00_labels"=>labels_ok,
                   "maximum_SO5_root1"=>max_root1,
                   "maximum_SO5_root2"=>max_root2,
                   "maximum_Lplus"=>max_raise,
                   "maximum_Cplus"=>max_C,
                   "maximum_orthogonality"=>max_orth)
    report["target_prechecks"]=prechecks
    prepass=labels_ok && maximum((max_root1,max_root2,max_raise,max_C,max_orth))<2e-8
    report["target_prechecks_pass"]=prepass
    if prepass
        original_root=normpath(joinpath(@__DIR__,"../../../.."))
        oracle_path=joinpath(original_root,"beta_v0.3.0","research",
                             "so5_standalone_20260921","local_N6",
                             "standalone_N6.toml")
        oracle=TOML.parsefile(oracle_path)
        reference=oracle["energies"]
        report["oracle_path"]=oracle_path
        report["oracle_coupling"]=oracle["coupling"]
        try
            result=D.validate_target(basis,6;coupling=-0.9437,reference,
                                     deadline,max_rss_bytes=8*1024^3,
                                     max_output_entries=5_000_000)
            report["energies"]=result.energies
            report["physics_checks"]=result.checks
            report["H_action_seconds"]=result.H_action_seconds
            report["validation_seconds"]=result.validation_seconds
            report["physics_pass"]=maximum(values(result.checks))<2e-8
        catch err
            report["physics_pass"]=false
            report["physics_failure"]=sprint(showerror,err)
        end
    end
end
report["total_seconds"]=time()-started
report["final_rss_high_water_bytes"]=Int(Sys.maxrss())
open(joinpath(@__DIR__,"n6_physics.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println((get(report,"physics_pass",false),get(report,"physics_failure",""),
         built.complete,built.singlet_rank,built.target_rank,report["total_seconds"]))
get(report,"physics_pass",false) ||
    error("N6 complete-spectrum physics gate failed; see n6_physics.toml")
end
main()
