# N4/N6 migration smoke. Only creates a NEW output and test import contract.
using Test
include(joinpath(@__DIR__,"half_resume.jl"))
function smoke(args)
    length(args)==3||error("usage: smoke_resume.jl N LEGACY_HALF_ROOT NEW_OUTPUT")
    n=parse(Int,args[1]);n in (4,6)||error("Small-N smoke only")
    legacy=abspath(args[2]);root=abspath(args[3]);mkpath(root)
    original=Dict(p=>sha(joinpath(legacy,split(p,'/')...)) for p in ALLOWED_FILES)
    m=Dict("schema"=>"half-legacy-import-v1","N"=>n,"g"=>.9437,"julia_version"=>string(VERSION),
        "legacy_runner_sha256"=>OLD_RUNNER,"legacy_model_sha256"=>MODEL_SHA,"frozen_run_sha256"=>"standalone_lowN_reference",
        "provenance"=>"Local N$n legacy half smoke fixture, immutable original baseline payloads",
        "files"=>original,"sizes"=>Dict(p=>filesize(joinpath(legacy,split(p,'/')...)) for p in ALLOWED_FILES))
    mp=joinpath(root,"smoke_import.toml");puttoml(mp,m)
    @test manifest(mp)==m
    idx=preflight_legacy(legacy,m);@test idx.meta==expected_legacy(m)
    @test_throws ErrorException import_file(legacy,m,"blocks/L1/eig.ckpt/payload.jls")
    bad=deepcopy(m);bad["files"][ALLOWED_FILES[3]]=repeat("0",64)
    @test_throws ErrorException import_file(legacy,bad,ALLOWED_FILES[3])
    # Regenerate test-file hashes after deliberately changing index metadata: FULL tuple checks must still reject.
    for (key,value) in ((:production_sha,repeat("0",64)),(:half_model_sha,repeat("0",64)),(:package_sha,OPT_PACKAGE),(:g,.94),(:total_sector,(2n,2,2)))
        target=joinpath(root,"negative_"*string(key));mkpath(joinpath(target,"blocks","L0","eig.ckpt"))
        changed=merge(idx,(meta=merge(idx.meta,NamedTuple{(key,)}((value,))),))
        f=joinpath(target,"blocks","L0","eig.ckpt","index.jls");open(io->serialize(io,changed),f,"w")
        write(joinpath(dirname(f),"index.sha256.txt"),sha(f)*"\n")
        bm=deepcopy(m);bm["files"][ALLOWED_FILES[3]]=sha(f);bm["sizes"][ALLOWED_FILES[3]]=filesize(f)
        # A tiny index-only full-metadata gate avoids copying payloads even in negative fixtures.
        readback=import_file(target,bm,ALLOWED_FILES[3]);@test_throws ErrorException validate_legacy_index(readback,bm)
    end
    badpayload=deepcopy(m);badpayload["files"][ALLOWED_FILES[1]]=repeat("0",64)
    @test_throws ErrorException legacy_segment(legacy,badpayload)
    stagestub=joinpath(root,"negative_stage");mkpath(joinpath(stagestub,"segment.ckpt"))
    original_segment=import_file(legacy,m,ALLOWED_FILES[1]);altered_segment=merge(original_segment,(stage="eig",))
    sf=joinpath(stagestub,"segment.ckpt","payload.jls");open(io->serialize(io,altered_segment),sf,"w")
    write(joinpath(dirname(sf),"sha256.txt"),sha(sf)*"\n")
    badstage=deepcopy(m);badstage["files"][ALLOWED_FILES[1]]=sha(sf);badstage["sizes"][ALLOWED_FILES[1]]=filesize(sf)
    @test_throws ErrorException legacy_segment(stagestub,badstage)
    run_resume("preflight",root,legacy,"-",mp,Threads.nthreads())
    run_resume("L1",root,legacy,"-",mp,Threads.nthreads())
    run_resume("measure",root,legacy,"-",mp,Threads.nthreads())
    r=TOML.parsefile(joinpath(root,"paper_phi_phi_J.toml"))
    @test abs(r["f_phi_phi_J"]-REF_J[n])<1e-7
    @test abs(r["f_phi_phi_T"]-REF_T[n])<1e-7
    @test r["legacy_package_sha256"]==BASE_PACKAGE&&r["optimized_package_sha256"]==OPT_PACKAGE
    @test sha(joinpath(root,"paper_phi_phi_J.csv"))==r["csv_sha256"]
    @test !ispath(joinpath(root,"blocks","L0"))
    @test original==Dict(p=>sha(joinpath(legacy,split(p,'/')...)) for p in ALLOWED_FILES)
    # Resume the new L1/measurement without recomputing or rewriting either producer's payload.
    newsha=sha(joinpath(root,"blocks","L1","eig.ckpt","payload.jls"))
    run_resume("L1",root,legacy,"-",mp,Threads.nthreads());run_resume("measure",root,legacy,"-",mp,Threads.nthreads())
    @test newsha==sha(joinpath(root,"blocks","L1","eig.ckpt","payload.jls"))
    puttoml(joinpath(root,"smoke_result.toml"),Dict("status"=>"passed","N"=>n,"f_phi_phi_J"=>r["f_phi_phi_J"],"f_phi_phi_T"=>r["f_phi_phi_T"],
        "legacy_unchanged"=>true,"legacy_before_after_sha256"=>original,"new_L1_sha256"=>newsha,"no_L0_eigensolve"=>true,"new_L1_resume_unchanged"=>true,
        "harness_sha256"=>sha(@__FILE__),"runner_sha256"=>sha(joinpath(@__DIR__,"half_resume.jl"))))
    println("SMOKE_RESUME_PASS N=",n)
end
smoke(ARGS)
