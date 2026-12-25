#!/usr/bin/env julia
# Invoked only after root's explicit correctness/performance acceptance. It never
# stops/submits jobs. Source production paths are read-only; all writes are new.
include(joinpath(@__DIR__,"../production/code/common.jl"))
using Dates
function old_tree(root)
    files=sort([joinpath(d,n) for (d,_,ns) in walkdir(root) for n in ns if endswith(n,".jl")])
    bytes2hex(sha256(join((replace(relpath(f,root),'\\'=>'/')*":"*hashfile(f) for f in files),"\n")))
end
function old_semantic(p,code,current)
    # Old code does not expose semantic_identity. Its literal model, phase,
    # generator and solver source hashes are authenticated separately below.
    sem=semantic_identity(p)
    p["source_root"]==current["source_root"]||error("Old profile points at a different original source root")
    if p["N"]==11
        manifest=current["source_manifest_path"];hashfile(manifest)==current["source_manifest_sha"]||error("Frozen source manifest changed")
        pins=TOML.parsefile(manifest)["sha256"]
        for (relative,expected) in pins
            hashfile(joinpath(p["source_root"],relative))==expected||error("Old original source differs from frozen manifest")
        end
    end
    # This manifest is independent new authentication of the same original bytes;
    # it is recorded in the import receipt, never inserted into old payload fields.
    merge(sem,(source_manifest_sha=get(current,"source_manifest_sha","explicit_low_N_fixture"),physical_model_sha=hashfile(joinpath(code,"physical_model.jl")),c2_phase_sha=hashfile(joinpath(code,"so5_c2_density_phase.jl")),generator_sha=hashfile(joinpath(code,"ZhouGenerator.jl"))))
end
function kind_paths(root,kind)
    base=joinpath(root,kind=="target" ? "targets" : kind=="attempt" ? "attempts" : "kk/edges")
    isdir(base)||return String[]
    sort([d for (d,_,names) in walkdir(base) if endswith(d,".ckpt")&&"payload.jls" in names&&"sha256.txt" in names])
end
function raw_identity_gate(v,kind,p,oldprofile,oldcode,oldsem)
    m=CheckpointImport.producer_identity(v,kind)
    m.profile_sha==hashfile(oldprofile)&&m.code_sha==old_tree(oldcode)&&m.package_sha==PACKAGE_SHA||error("Old producer pins differ")
    runner=kind=="kk_edge" ? "run_kk.jl" : "extend_targets.jl"
    m.runner_sha==hashfile(joinpath(oldcode,runner))||error("Old runner source differs")
    if kind=="kk_edge"
        m.generator_sha==oldsem.generator_sha||error("Old generator source differs")
    else
        v.source_run_sha==p["source_run_sha256"]&&v.basis_sha==p["basis_sha256"]||error("Old source run/basis differs")
    end
end
function import_one(source,dest,kind,p,profile,oldprofile,oldcode,sem,oldsem,gate)
    islink(source)&&error("Symlink checkpoint import forbidden")
    payload=joinpath(source,"payload.jls");islink(payload)&&error("Symlink payload forbidden")
    before=file_signature(payload);expected=strip(read(joinpath(source,"sha256.txt"),String));hashfile(payload)==expected||error("Old source checkpoint SHA failed")
    if isdir(dest)
        q=kind in ("target","attempt") ? checked_checkpoint_metadata(dest) : checked_checkpoint_cached(dest)
        verify=CheckpointImport.verify_import_receipt(dest,q,p,profile;kind,semantic_identity=sem,execution_policy=execution_policy(p),code_sha=code_sha(),verified_payload_sha=hashfile(joinpath(dest,"payload.jls")))
        hashfile(joinpath(dest,"payload.jls"))==expected||error("Destination conflicts with source snapshot")
        return Dict("source"=>source,"destination"=>dest,"kind"=>kind,"payload_sha256"=>expected,"status"=>"already_imported_identical")
    end
    ispath(dest)&&error("Import destination exists but is not checkpoint")
    mkpath(dirname(dest));pending=mktempdir(dirname(dest);prefix=".import-pending-")
    try
        cp(payload,joinpath(pending,"payload.jls"));cp(joinpath(source,"sha256.txt"),joinpath(pending,"sha256.txt"))
        hashfile(joinpath(pending,"payload.jls"))==expected&&file_signature(payload)==before&&strip(read(joinpath(source,"sha256.txt"),String))==expected||error("Source changed during copy; original retained")
        q=open(deserialize,joinpath(pending,"payload.jls"));q isa NamedTuple||error("Bad imported payload")
        raw_identity_gate(q,kind,p,oldprofile,oldcode,oldsem);CheckpointImport.validate_record(q,kind;full_vectors=kind in ("target","attempt"))
        m=CheckpointImport.producer_identity(q,kind)
        receipt=Dict{String,Any}("schema"=>"zhou-semantic-checkpoint-import-v1","kind"=>kind,"source_checkpoint"=>abspath(source),"source_job_id"=>get(p,"import_source_job_id","not_declared"),"payload_sha256"=>expected,
            "producer_profile_sha256"=>m.profile_sha,"producer_code_sha256"=>m.code_sha,"producer_runner_sha256"=>m.runner_sha,"producer_package_sha256"=>m.package_sha,
            "producer_semantic_identity"=>CheckpointImport.plain(oldsem),"semantic_identity"=>CheckpointImport.plain(sem),"semantic_sha256"=>semantic_digest(p),
            "consumer_code_sha256"=>code_sha(),"consumer_profile_sha256"=>hashfile(profile),"consumer_execution_policy"=>CheckpointImport.plain(execution_policy(p)),"acceptance_manifest_sha256"=>gate.sha,
            "validation_status"=>kind=="target" ? "passed_import_target_contract" : kind=="attempt" ? "passed_import_attempt_requires_guard" : "passed_import_raw_edge_requires_reprojection",
            "original_payload_and_producer_metadata_unchanged"=>true,"importer_sha256"=>hashfile(@__FILE__))
        if kind in ("target","attempt")
            record=(;(k=>getproperty(q,k) for k in propertynames(q) if k!=:V)...)
            envelope=(payload_sha=expected,record=record,vector_shape=size(q.V),vector_type=string(eltype(q.V)))
            index=joinpath(pending,"index.jls");open(io->serialize(io,envelope),index,"w");write(joinpath(pending,"index.sha256.txt"),hashfile(index)*"\n");receipt["index_sha256"]=hashfile(index)
        else
            receipt["original_source_eig_sha256"]=m.source_sha;receipt["target_payload_sha256"]=m.target_sha
        end
        open(joinpath(pending,"import_receipt.toml"),"w") do io;TOML.print(io,receipt;sorted=true);end
        CheckpointImport.verify_import_receipt(pending,q,p,profile;kind,semantic_identity=sem,execution_policy=execution_policy(p),code_sha=code_sha(),verified_payload_sha=expected)
        mv(pending,dest)
        Dict("source"=>source,"destination"=>dest,"kind"=>kind,"payload_sha256"=>expected,"status"=>receipt["validation_status"],"receipt_sha256"=>hashfile(joinpath(dest,"import_receipt.toml")))
    finally
        # Failed private staging directories are retained for diagnosis. They do
        # not end in .ckpt and cannot be mistaken for accepted checkpoints.
        isdir(pending)&&println(stderr,"IMPORT_PENDING_PRESERVED ",pending)
    end
end
function main(args)
    length(args) in (4,5)||error("import_checkpoints.jl NEW_PROFILE OLD_PROFILE OLD_CODE OLD_RESULTS [target,attempt,kk_edge]")
    profile,oldprofile,oldcode,oldroot=abspath.(args[1:4]);p=load_profile(profile);old=TOML.parsefile(oldprofile);sem=semantic_identity(p);oldsem=old_semantic(old,oldcode,p)
    CheckpointImport.plain(sem)==CheckpointImport.plain(oldsem)||error("Old/new physical or numerical contract differs")
    gate=CheckpointImport.acceptance(p,sem,code_sha())
    old_tree(oldcode) in gate.data["accepted_producer_code_sha256"]&&hashfile(oldprofile) in gate.data["accepted_producer_profile_sha256"]||error("Old release absent from independent acceptance")
    destroot=abspath(p["output_root"]);sep=Sys.iswindows() ? '\\' : '/';destroot!=oldroot&&!startswith(destroot,oldroot*string(sep))||error("Import may not write inside old production")
    kinds=length(args)==5 ? split(args[5],",") : ["target","attempt","kk_edge"];all(k->k in ("target","attempt","kk_edge"),kinds)||error("Bad import kind")
    entries=Any[]
    for kind in ("target","attempt","kk_edge")
        kind in kinds||continue
        for source in kind_paths(oldroot,kind)
            dest=joinpath(destroot,relpath(source,oldroot))
            push!(entries,import_one(source,dest,kind,p,profile,oldprofile,oldcode,sem,oldsem,gate));GC.gc()
        end
    end
    mkpath(joinpath(destroot,"migration"));name=Dates.format(now(UTC),dateformat"yyyymmddTHHMMSS")*"_pid$(getpid()).toml"
    write_toml(joinpath(destroot,"migration",name),Dict("schema"=>"n11-checkpoint-import-batch-v1","status"=>"completed","source_root"=>oldroot,"destination_root"=>destroot,"acceptance_manifest_sha256"=>gate.sha,"semantic_sha256"=>semantic_digest(p),"entries"=>entries,"note"=>"Source may still produce later checkpoints; cutover root must stop old writer, retake snapshot, and rerun import. No scheduler action here."))
    println("IMPORT_BATCH_PASS entries=",length(entries))
end
main(ARGS)
