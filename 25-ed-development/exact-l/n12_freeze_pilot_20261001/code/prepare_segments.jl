# Import a same-package, complete N12 segment checkpoint into a NEW frozen-runner
# checkpoint schema. Original source/checkpoint bytes remain read-only.
using TOML
const RUNNER=joinpath(@__DIR__,"run_so5_resume.jl")
source=read(RUNNER,String)
endswith(strip(source),"run_so5(ARGS)") || error("Unexpected frozen runner ending")
Base.include_string(Main,source[1:last(findlast("\nrun_so5(ARGS)",source))-length("\nrun_so5(ARGS)")],RUNNER)

function prepare(args)
    p=parse_settings(args);meta=p.meta
    p.nm==12 && p.nev==10 && p.lmax==2 && p.g==0.9753477137817606 || error("Wrong pilot profile")
    meta.package_sha=="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b" || error("Wrong package")
    meta.runner_sha=="83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf" || error("Wrong runner")
    donor=ENV["N12_DONOR_SEGMENTS"]
    expected_sha="ed245f1c01a174397aaaddfb1e1b321656d8f18a240ff708f957aa4cdcb44df8"
    data=joinpath(donor,"payload.jls")
    strip(read(joinpath(donor,"sha256.txt"),String))==expected_sha || error("Donor sidecar mismatch")
    sha_file(data)==expected_sha || error("Donor payload mismatch")
    filesize(data)==49340348110 || error("Donor size mismatch")
    target=joinpath(p.root,"segment_spaces.ckpt")
    segment_meta=(format=FORMAT,stage="segments",nm=p.nm,source_sha=meta.source_sha,
        package_sha=meta.package_sha,runner_sha=meta.runner_sha,helper_sha=meta.helper_sha,
        julia_version=meta.julia_version,element_type=meta.element_type)
    if isdir(target)
        isfile(joinpath(target,"import_provenance.toml")) || error("Missing import provenance")
        receipt=TOML.parsefile(joinpath(target,"import_provenance.toml"))
        receipt["donor_sha256"]==expected_sha || error("Wrong donor receipt")
        checked_load(target,segment_meta)
        println("SEGMENT_IMPORT_ALREADY_VERIFIED");return
    end
    saved=open(deserialize,data);m=saved.meta
    m.format=="zhou-so5-n12-resource-segments-v1" && m.nm==12 && m.package_mode=="original" || error("Wrong donor schema")
    m.package_sha==meta.package_sha && m.runner_sha==meta.runner_sha || error("Source identity mismatch")
    m.helper_sha==meta.c2_phase_sha && m.julia_version==string(VERSION) || error("Helper/runtime mismatch")
    m.element_type=="Float64" && m.nst_max=="all_zero_full" || error("Truncated or wrong element basis")
    spaces=saved.spaces;length(spaces)==3 || error("Missing segment group")
    ranks=Int[]
    for sp in spaces
        size(sp.sec,2)==25 && length(sp.bs)==25 && length(sp.sts)==25 || error("Incomplete segment sectors")
        all(length(sp.ptr_st[i])==length(sp.l_rng[i])+1 for i=1:25) || error("Bad pointers")
        all(size(sp.sts[i],2)==sp.ptr_st[i][end]-sp.ptr_st[i][1] for i=1:25) || error("Bad columns")
        push!(ranks,sum(size(x,2) for x in sp.sts))
    end
    ranks==[32482,54839,28257] || error("Wrong complete group ranks: $ranks")
    atomically_save(target,(meta=segment_meta,spaces=spaces))
    receipt=Dict("donor_path"=>donor,"donor_sha256"=>expected_sha,
        "donor_format"=>m.format,"donor_package_sha256"=>m.package_sha,
        "target_format"=>FORMAT,"target_sha256"=>strip(read(joinpath(target,"sha256.txt"),String)),
        "group_ranks"=>ranks,"adapter_sha256"=>sha_file(@__FILE__),
        "basis_changed"=>false,"note"=>"New schema envelope only; complete same-package basis reused")
    open(joinpath(target,"import_provenance.toml"),"w") do io;TOML.print(io,receipt;sorted=true);end
    println("SEGMENT_IMPORT_COMPLETE ranks=$ranks")
end
prepare(ARGS)
