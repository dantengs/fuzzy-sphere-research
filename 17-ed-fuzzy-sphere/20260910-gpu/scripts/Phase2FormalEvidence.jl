module Phase2FormalEvidence

"""Fail-closed component runner for the P2-F0/P2-F1 evidence bundle.

This module intentionally contains no O(5) sector loading, cache access, streaming,
or performance claim.  Its only inputs are the frozen synthetic fixtures exported by
`Phase2HalfCSC`.  The PowerShell launcher owns external PID-bound telemetry and the
top-level receipt; this component owns the measured backend computations.
"""

include(joinpath(@__DIR__, "Phase2HalfCSC.jl"))
using .Phase2HalfCSC
using CUDA
using Dates
using FuzzifiED
using KrylovKit
using LinearAlgebra
using SHA
using SparseArrays

export run_formal_component, read_strict_json, write_json, verify_receipt_semantics!,
       verify_phase2_formal_evidence!

const COMPONENT_SCHEMA = "phase2-half-csc-formal-component-v1"
const SHA_RE = r"^[0-9a-f]{64}$"

sha256_file(path::AbstractString) = bytes2hex(sha256(read(path)))

function _json_escape(io, s::AbstractString)
    print(io, '"')
    for c in s
        c == '"' ? print(io, "\\\"") : c == '\\' ? print(io, "\\\\") :
        c == '\b' ? print(io, "\\b") : c == '\f' ? print(io, "\\f") :
        c == '\n' ? print(io, "\\n") : c == '\r' ? print(io, "\\r") :
        c == '\t' ? print(io, "\\t") : Int(c) < 0x20 ? print(io, "\\u", lpad(string(Int(c), base=16), 4, '0')) : print(io, c)
    end
    print(io, '"')
end

"""Small strict JSON writer: evidence files are UTF-8, finite, and BOM-free."""
function _write_json(io, value)
    if value === nothing; print(io, "null")
    elseif value isa Bool; print(io, value ? "true" : "false")
    elseif value isa AbstractString; _json_escape(io, value)
    elseif value isa Integer; print(io, value)
    elseif value isa AbstractFloat
        isfinite(value) || error("nonfinite values are prohibited in evidence JSON")
        print(io, repr(value))
    elseif value isa AbstractVector || value isa Tuple
        print(io, '['); for (i, item) in enumerate(value); i > 1 && print(io, ','); _write_json(io, item); end; print(io, ']')
    elseif value isa AbstractDict
        print(io, '{'); first_item = true
        for key in sort!(String.(collect(keys(value))))
            first_item || print(io, ','); first_item = false
            _json_escape(io, key); print(io, ':'); _write_json(io, value[key])
        end
        print(io, '}')
    else
        error("unsupported JSON evidence value $(typeof(value))")
    end
end

function write_json(path::AbstractString, value)
    open(path, "w") do io
        _write_json(io, value)
        print(io, '\n')
    end
    path
end

# A deliberately small strict parser keeps replay independent of optional Julia JSON
# packages and rejects duplicate object keys and trailing data.
mutable struct _JsonCursor
    bytes::Vector{UInt8}
    pos::Int
end
_skip!(c::_JsonCursor) = (while c.pos <= length(c.bytes) && c.bytes[c.pos] in (0x20,0x09,0x0a,0x0d); c.pos += 1; end)
function _take!(c::_JsonCursor, byte::UInt8)
    _skip!(c); c.pos <= length(c.bytes) && c.bytes[c.pos] == byte || error("malformed JSON")
    c.pos += 1
end
function _json_string!(c::_JsonCursor)
    _take!(c, 0x22); out = IOBuffer()
    while c.pos <= length(c.bytes)
        b = c.bytes[c.pos]; c.pos += 1
        b == 0x22 && return String(take!(out))
        b < 0x20 && error("control byte in JSON string")
        if b != 0x5c; write(out, b); continue; end
        c.pos <= length(c.bytes) || error("truncated JSON escape")
        e = c.bytes[c.pos]; c.pos += 1
        e == 0x22 ? write(out, 0x22) : e == 0x5c ? write(out, 0x5c) : e == 0x2f ? write(out, 0x2f) :
        e == 0x62 ? write(out, 0x08) : e == 0x66 ? write(out, 0x0c) : e == 0x6e ? write(out, 0x0a) :
        e == 0x72 ? write(out, 0x0d) : e == 0x74 ? write(out, 0x09) : error("unsupported JSON escape")
    end
    error("unterminated JSON string")
end
function _literal!(c::_JsonCursor, token::String, value)
    bytes = codeunits(token); c.pos + length(bytes) - 1 <= length(c.bytes) || error("truncated JSON literal")
    c.bytes[c.pos:c.pos+length(bytes)-1] == bytes || error("invalid JSON literal"); c.pos += length(bytes); value
end
function _json_number!(c::_JsonCursor)
    start = c.pos
    while c.pos <= length(c.bytes) && c.bytes[c.pos] in codeunits("-+0123456789.eE"); c.pos += 1; end
    text = String(c.bytes[start:c.pos-1]); isempty(text) && error("invalid JSON number")
    value = occursin(r"[.eE]", text) ? tryparse(Float64, text) : tryparse(Int, text)
    value === nothing && error("invalid JSON number"); value isa AbstractFloat && !isfinite(value) && error("nonfinite JSON number"); value
end
function _json_value!(c::_JsonCursor)
    _skip!(c); c.pos <= length(c.bytes) || error("truncated JSON")
    b = c.bytes[c.pos]
    b == 0x22 && return _json_string!(c)
    if b == 0x7b
        c.pos += 1; d = Dict{String,Any}(); _skip!(c)
        if c.pos <= length(c.bytes) && c.bytes[c.pos] == 0x7d; c.pos += 1; return d; end
        while true
            key = _json_string!(c); haskey(d,key) && error("duplicate JSON key: $key"); _take!(c,0x3a); d[key] = _json_value!(c); _skip!(c)
            c.pos <= length(c.bytes) || error("truncated JSON object")
            c.bytes[c.pos] == 0x7d && (c.pos += 1; return d)
            _take!(c,0x2c)
        end
    elseif b == 0x5b
        c.pos += 1; a = Any[]; _skip!(c)
        if c.pos <= length(c.bytes) && c.bytes[c.pos] == 0x5d; c.pos += 1; return a; end
        while true
            push!(a,_json_value!(c)); _skip!(c); c.pos <= length(c.bytes) || error("truncated JSON array")
            c.bytes[c.pos] == 0x5d && (c.pos += 1; return a); _take!(c,0x2c)
        end
    elseif b == 0x74; return _literal!(c,"true",true)
    elseif b == 0x66; return _literal!(c,"false",false)
    elseif b == 0x6e; return _literal!(c,"null",nothing)
    else; return _json_number!(c)
    end
end
function read_strict_json(path::AbstractString)
    bytes = read(path); length(bytes) >= 3 && bytes[1:3] == UInt8[0xef,0xbb,0xbf] && error("UTF-8 BOM is prohibited")
    c = _JsonCursor(bytes,1); value = _json_value!(c); _skip!(c); c.pos > length(c.bytes) || error("trailing JSON content"); value
end

_utc() = Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ")
_relative_error(a,b) = norm(a-b) / max(norm(a),norm(b),1.0)
_hash_text(text::AbstractString) = bytes2hex(sha256(codeunits(text)))
function _matrix_identity(fixture)
    h, full = fixture.half, fixture.full
    rows, cols, vals = findnz(full)
    full_text = join(("$i,$j,$(repr(v))" for (i,j,v) in zip(rows,cols,vals)), ';')
    half_text = "$(h.n)|$(join(h.colptr,','))|$(join(h.rowid,','))|$(join(repr.(h.values),','))"
    Dict("dimension"=>Int(h.n), "stored_nnz"=>length(h.values), "directed_nnz"=>nnz(full),
        "basis_sha256"=>"not-applicable", "full_matrix_sha256"=>_hash_text(full_text),
        "half_payload_sha256"=>_hash_text(half_text))
end
function _env_required(name)
    value=get(ENV,name,""); isempty(value) && error("$name is required for formal evidence"); value
end
function _git_lines(root, args...)
    cmd=Cmd(String["git","-C",String(root),String.(args)...])
    readlines(cmd)
end
function _device_identity(selector::Symbol)
    selector === :cpu && return Dict("name"=>"cpu-not-applicable","uuid"=>"not-applicable","compute_capability"=>"0.0")
    CUDA.functional() || error("requested CUDA backend is unavailable; fallback is prohibited")
    dev=CUDA.device(); uuid=string(CUDA.uuid(dev)); expected=_env_required("PHASE2_EVIDENCE_DEVICE_UUID")
    replace(lowercase(uuid),"gpu-"=>"") == replace(lowercase(expected),"gpu-"=>"") || error("CUDA device UUID differs from external prelaunch identity")
    Dict("name"=>CUDA.name(dev),"uuid"=>uuid,"compute_capability"=>"$(CUDA.capability(dev).major).$(CUDA.capability(dev).minor)")
end
function _wait_for_launcher!(selector::Symbol)
    selector === :cpu && return
    ready=_env_required("PHASE2_EVIDENCE_READY_PATH"); release=_env_required("PHASE2_EVIDENCE_RELEASE_PATH")
    open(ready,"w") do io; print(io,"ready\n"); end
    deadline=time()+120.0
    while !isfile(release)
        time() > deadline && error("launcher did not release CUDA component within 120 seconds")
        sleep(0.02)
    end
end
function _timing_sum(records)
    Dict(key=>sum(getfield(r.timings,key) for r in records) for key in (:setup_seconds,:h2d_seconds,:kernel_seconds,:d2h_seconds,:total_seconds))
end

function run_formal_component()
    root=_env_required("PHASE2_EVIDENCE_ROOT"); stage=_env_required("PHASE2_EVIDENCE_STAGE"); selector=Symbol(_env_required("PHASE2_EVIDENCE_SELECTOR")); output=_env_required("PHASE2_EVIDENCE_COMPONENT_PATH")
    stage in ("P2-F0","P2-F1") || error("formal harness is restricted to P2-F0/P2-F1")
    stage == "P2-F0" && selector !== :cpu && error("P2-F0 requires CPU selector")
    stage == "P2-F1" && !(selector in (:upstream_cuda,:half_csc_cuda)) && error("P2-F1 requires a CUDA selector")
    started=_utc(); pid=getpid(); invocation=_env_required("PHASE2_EVIDENCE_INVOCATION_UUID")
    contract_sha=_env_required("PHASE2_EVIDENCE_CONTRACT_SHA256"); contract_sha == phase2_contract_sha256() || error("contract bytes differ from launcher hash")
    git_head=_env_required("PHASE2_EVIDENCE_GIT_HEAD"); git_branch=_env_required("PHASE2_EVIDENCE_GIT_BRANCH")
    _git_lines(root,"rev-parse","HEAD") == [git_head] || error("Git HEAD changed after launch")
    _git_lines(root,"branch","--show-current") == [git_branch] || error("Git branch changed after launch")
    isempty(_git_lines(root,"status","--porcelain")) || error("formal evidence requires a clean Git worktree")
    selector !== :cpu && !CUDA.functional() && error("CUDA unavailable; CPU fallback is prohibited")
    device=_device_identity(selector)
    # CUDA setup precedes the handshake so the external sampler can bind the actual Julia CUDA process.
    fixtures=phase2_fixtures(); prepared=Dict{String,Any}(); upstreams=Dict{String,Any}()
    for id in PHASE2_FIXTURE_IDS
        prepared[id]=prepare_backend(fixtures[id].full,selector)
        if selector === :half_csc_cuda
            upstreams[id]=prepare_backend(fixtures[id].full,:upstream_cuda)
        end
    end
    _wait_for_launcher!(selector)
    comparisons=Dict{String,Any}(); raw_pairs=Dict{String,Any}(); timing_records=Any[]; identities=Dict{String,Any}()
    for id in PHASE2_FIXTURE_IDS
        fixture=fixtures[id]; identities[id]=_matrix_identity(fixture); vectors=phase2_vectors(id)
        cpu=prepare_backend(fixture.full,:cpu); candidate=prepared[id]; upstream=get(upstreams,id,nothing)
        bilinear=Float64[]
        for (left,right) in (("random-1","random-2"),("random-2","random-3"),("random-3","ones"))
            u,v=vectors[left],vectors[right]; hu=apply_backend(candidate,u); hv=apply_backend(candidate,v)
            push!(bilinear,abs(dot(u,hv)-dot(hu,v))/max(abs(dot(u,hv)),abs(dot(hu,v)),1.0))
        end
        raw_pairs[id]=Dict("pairs"=>[Dict("left"=>p[1],"right"=>p[2],"defect"=>bilinear[i]) for (i,p) in enumerate((("random-1","random-2"),("random-2","random-3"),("random-3","ones")))])
        for vector_id in PHASE2_VECTOR_IDS
            x=vectors[vector_id]; cpu_y=apply_backend(cpu,x); run1=apply_backend_with_timings(candidate,x); repeats=[run1.y]
            append!(timing_records,[run1]); for _ in 2:3; push!(repeats,apply_backend(candidate,x)); end
            upstream_y=upstream === nothing ? nothing : apply_backend(upstream,x)
            reference = selector === :cpu ? Vector{Float64}(Matrix(fixture.full)*x) : selector === :upstream_cuda ? cpu_y : upstream_y
            reference_backend = selector === :cpu ? "dense_cpu_oracle" : selector === :upstream_cuda ? "cpu" : "upstream_cuda"
            err=_relative_error(reference,repeats[1]); spread=maximum(_relative_error(repeats[1],y) for y in repeats); defect=maximum(bilinear)
            comparisons["$id|$vector_id"]=Dict("reference_backend"=>reference_backend,"candidate_backend"=>String(selector),"matvec_relative_error"=>err,"hermiticity_bilinear_defect"=>defect,"repeat_relative_spread"=>spread,"pass"=>(err<=1e-12 && defect<=1e-12 && spread<=1e-12),"vector_sha256"=>_hash_text(join(repr.(x),",")),"cpu_output_sha256"=>_hash_text(join(repr.(cpu_y),",")),"upstream_output_sha256"=>(upstream_y === nothing ? "not-executed" : _hash_text(join(repr.(upstream_y),","))),"candidate_output_sha256"=>_hash_text(join(repr.(repeats[1]),",")))
        end
    end
    timings=_timing_sum(timing_records); ended=_utc()
    component=Dict("schema_version"=>COMPONENT_SCHEMA,"validation_stage"=>stage,"backend_selector"=>String(selector),"command"=>_env_required("PHASE2_EVIDENCE_COMMAND"),"contract"=>Dict("relative_path"=>"docs/ai/phase2-half-csc-contract.json","sha256"=>contract_sha),"source_manifest"=>Dict("relative_path"=>"source_manifest.json","sha256"=>_env_required("PHASE2_EVIDENCE_SOURCE_MANIFEST_SHA256")),"project"=>Dict("sha256"=>_env_required("PHASE2_EVIDENCE_PROJECT_SHA256")),"manifest"=>Dict("sha256"=>_env_required("PHASE2_EVIDENCE_MANIFEST_SHA256")),"git"=>Dict("branch"=>git_branch,"head"=>git_head,"status"=>String[]),"process"=>Dict("pid"=>pid,"invocation_uuid"=>invocation,"started_utc"=>started,"ended_utc"=>ended),"environment"=>Dict("julia_version"=>string(VERSION),"cuda_jl_version"=>string(pkgversion(CUDA)),"fuzzified_version"=>string(pkgversion(FuzzifiED)),"krylovkit_version"=>string(pkgversion(KrylovKit)),"cuda_driver_runtime"=>(selector === :cpu ? "not-applicable" : sprint(CUDA.versioninfo)),"cuda_functional"=>(selector === :cpu ? CUDA.functional() : true),"device"=>device),"matrix_identities"=>identities,"comparisons"=>comparisons,"bilinear_pairs"=>raw_pairs,"timings"=>Dict(String(k)=>v for (k,v) in timings),"execution_attestation"=>Dict("executed_backend"=>String(selector),"scalar_indexing"=>false,"unified_memory_fallback"=>false,"host_compute_fallback"=>false,"full_matrix_materialized"=>(selector !== :half_csc_cuda),"cache_io"=>false))
    write_json(output,component); component
end

function verify_receipt_semantics!(receipt_path::AbstractString)
    receipt=read_strict_json(receipt_path); receipt isa AbstractDict || error("receipt root must be an object")
    validate_phase2_receipt!(receipt); receipt
end

const FORMAL_SOURCE_FILES = [
    "docs/ai/phase2-half-csc-contract.json", "docs/ai/phase2-half-csc-contract.md",
    "schemas/phase2_half_csc_poc_receipt.schema.json", "schemas/phase2_half_csc_formal_evidence.schema.json",
    "scripts/Phase2HalfCSC.jl", "scripts/Phase2FormalEvidence.jl",
    "scripts/run_phase2_half_csc_formal.jl", "scripts/run_phase2_half_csc_formal.ps1",
    "scripts/verify_phase2_half_csc_receipt.jl", "scripts/verify_phase2_half_csc_receipt.ps1",
    "scripts/verify_phase2_half_csc_formal_evidence.jl"]
const FORMAL_LEAVES = Dict("receipt_relative_path"=>"phase2_receipt.json",
    "component_relative_path"=>"phase2_component.json", "stdout_relative_path"=>"stdout.log",
    "stderr_relative_path"=>"stderr.log", "telemetry_relative_path"=>"external_gpu_telemetry.json",
    "source_manifest_relative_path"=>"source_manifest.json")

function _exact_keys(d::AbstractDict, required_keys, label)
    Set(String.(Base.keys(d))) == Set(required_keys) || error("$label has missing or unknown keys")
end
_sha(x) = x isa AbstractString && occursin(SHA_RE,x)
function _direct_evidence_file(run_root::AbstractString, relative::AbstractString, expected_leaf::AbstractString)
    relative == expected_leaf || error("evidence relative path must be exactly $expected_leaf")
    root=realpath(run_root); path=joinpath(root,relative)
    isfile(path) || error("evidence file missing: $relative")
    islink(path) && error("symlink/reparse-point evidence file is prohibited: $relative")
    dirname(realpath(path)) == root || error("evidence path escapes run root: $relative")
    path
end
function _must_hash(path, expected, label)
    _sha(expected) || error("$label hash is malformed")
    sha256_file(path) == expected || error("$label hash mismatch")
end
function _rfc3339(s, label)
    s isa AbstractString || error("$label must be a string")
    occursin(r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d\.\d{3}Z$",s) || error("$label must be canonical RFC3339 UTC milliseconds")
    DateTime(s,dateformat"yyyy-mm-ddTHH:MM:SS.sssZ")
end
function _normal_uuid(s)
    lowercase(replace(String(s),r"^GPU-"i=>""))
end
function _verify_source_manifest!(path, root, expected_sha)
    _must_hash(path,expected_sha,"source manifest"); m=read_strict_json(path); m isa AbstractDict || error("source manifest root must be an object")
    _exact_keys(m,("schema_version","entries"),"source manifest"); m["schema_version"]=="phase2-half-csc-source-manifest-v1" || error("source manifest schema mismatch")
    entries=m["entries"]; entries isa AbstractVector || error("source manifest entries must be an array")
    length(entries)==length(FORMAL_SOURCE_FILES) || error("source manifest count mismatch")
    seen=Set{String}()
    for entry in entries
        entry isa AbstractDict || error("source manifest entry must be an object"); _exact_keys(entry,("relative_path","sha256"),"source manifest entry")
        rel=entry["relative_path"]
        rel isa AbstractString && rel in FORMAL_SOURCE_FILES || error("unexpected source manifest path")
        push!(seen,rel)
        _sha(entry["sha256"]) || error("source manifest entry hash malformed")
        file=joinpath(root,split(rel,'/')...); isfile(file) && !islink(file) || error("source manifest source is missing or linked")
        sha256_file(file)==entry["sha256"] || error("source manifest source hash mismatch: $rel")
    end
    seen==Set(FORMAL_SOURCE_FILES) || error("source manifest lacks an allowed source")
end

"""Verify an evidence wrapper without executing the workload or consulting a cache.

The verifier rehashes every direct evidence leaf, checks current clean Git identity and
the frozen source set, parses strict JSON, replays receipt semantics, and recomputes
the PID/device/peak facts from the immutable external telemetry log.
"""
function verify_phase2_formal_evidence!(wrapper_path::AbstractString;
        run_root::AbstractString=dirname(wrapper_path),
        expected_contract_sha256::AbstractString=phase2_contract_sha256(),
        expected_git_head::Union{Nothing,AbstractString}=nothing)
    islink(run_root) && error("run root reparse point is prohibited")
    run=realpath(run_root); wrapper=_direct_evidence_file(run,basename(wrapper_path),"phase2_formal_evidence.json")
    realpath(wrapper_path) == realpath(wrapper) || error("wrapper path differs from the declared run root")
    repo=realpath(only(_git_lines(run,"rev-parse","--show-toplevel")))
    evidence_parent=joinpath(repo,"results","phase2-half-csc")
    isdir(evidence_parent) && dirname(run)==realpath(evidence_parent) ||
        error("formal evidence run must be a direct directory under results/phase2-half-csc")
    d=read_strict_json(wrapper); d isa AbstractDict || error("formal evidence wrapper root must be an object")
    wrapper_keys=("schema_version","status","exit_code","contract_sha256","git_branch","git_head","git_status","command","process","receipt_relative_path","receipt_sha256","component_relative_path","component_sha256","stdout_relative_path","stdout_sha256","stderr_relative_path","stderr_sha256","telemetry_relative_path","telemetry_sha256","source_manifest_relative_path","source_manifest_sha256")
    _exact_keys(d,wrapper_keys,"formal evidence wrapper")
    d["schema_version"]=="phase2-half-csc-formal-evidence-v1" || error("formal evidence wrapper schema mismatch")
    d["status"] in ("computed_unvalidated","failed") || error("formal evidence status invalid")
    d["exit_code"] isa Integer && !(d["exit_code"] isa Bool) || error("formal evidence exit code invalid")
    _sha(d["contract_sha256"]) && d["contract_sha256"]==lowercase(expected_contract_sha256) || error("formal evidence contract mismatch")
    for (key,leaf) in FORMAL_LEAVES
        _direct_evidence_file(run,d[key],leaf)
    end
    receipt_path=_direct_evidence_file(run,d["receipt_relative_path"],"phase2_receipt.json")
    component_path=_direct_evidence_file(run,d["component_relative_path"],"phase2_component.json")
    stdout_path=_direct_evidence_file(run,d["stdout_relative_path"],"stdout.log")
    stderr_path=_direct_evidence_file(run,d["stderr_relative_path"],"stderr.log")
    telemetry_path=_direct_evidence_file(run,d["telemetry_relative_path"],"external_gpu_telemetry.json")
    sources_path=_direct_evidence_file(run,d["source_manifest_relative_path"],"source_manifest.json")
    for (path,key,label) in ((receipt_path,"receipt_sha256","receipt"),(component_path,"component_sha256","component"),(stdout_path,"stdout_sha256","stdout"),(stderr_path,"stderr_sha256","stderr"),(telemetry_path,"telemetry_sha256","telemetry"))
        _must_hash(path,d[key],label)
    end
    _verify_source_manifest!(sources_path,repo,d["source_manifest_sha256"])
    git_status=_git_lines(repo,"status","--porcelain"); isempty(git_status) || error("replay requires a clean Git worktree")
    d["git_status"] == String[] || error("formal evidence did not bind clean Git status")
    current_head=only(_git_lines(repo,"rev-parse","HEAD")); current_branch=only(_git_lines(repo,"branch","--show-current"))
    d["git_head"]==current_head && d["git_branch"]==current_branch || error("formal evidence Git identity differs from current checkout")
    expected_git_head === nothing || d["git_head"]==expected_git_head || error("formal evidence Git HEAD differs from expected head")
    receipt=read_strict_json(receipt_path); validate_phase2_receipt!(receipt;expected_contract_sha256=expected_contract_sha256)
    component=read_strict_json(component_path); component isa AbstractDict || error("component root must be an object")
    _exact_keys(component,("schema_version","validation_stage","backend_selector","command","contract","source_manifest","project","manifest","git","process","environment","matrix_identities","comparisons","bilinear_pairs","timings","execution_attestation"),"component")
    component["schema_version"]==COMPONENT_SCHEMA || error("component schema mismatch")
    component["validation_stage"]==receipt["validation_stage"] || error("component stage mismatch")
    component["backend_selector"]==receipt["backend_selector"] || error("component backend mismatch")
    component["command"]==d["command"] && receipt["provenance"]["test_command"]==d["command"] || error("command binding mismatch")
    component["contract"]["sha256"]==d["contract_sha256"] && receipt["contract_sha256"]==d["contract_sha256"] || error("contract cross-binding mismatch")
    _exact_keys(component["contract"],("relative_path","sha256"),"component contract binding")
    component["contract"]["relative_path"]=="docs/ai/phase2-half-csc-contract.json" || error("component contract path mismatch")
    _exact_keys(component["source_manifest"],("relative_path","sha256"),"component source-manifest binding")
    component["source_manifest"]["relative_path"]=="source_manifest.json" || error("component source-manifest path mismatch")
    _exact_keys(component["project"],("sha256",),"component Project binding")
    _exact_keys(component["manifest"],("sha256",),"component Manifest binding")
    _exact_keys(component["git"],("branch","head","status"),"component Git binding")
    component["source_manifest"]["sha256"]==d["source_manifest_sha256"] && receipt["provenance"]["source_manifest_sha256"]==d["source_manifest_sha256"] || error("source manifest cross-binding mismatch")
    component["project"]["sha256"]==receipt["provenance"]["project_sha256"] && component["manifest"]["sha256"]==receipt["provenance"]["manifest_sha256"] || error("Project/Manifest binding mismatch")
    _must_hash(joinpath(repo,"Project.toml"),receipt["provenance"]["project_sha256"],"Project.toml")
    _must_hash(joinpath(repo,"Manifest.toml"),receipt["provenance"]["manifest_sha256"],"Manifest.toml")
    component["git"]["head"]==d["git_head"] && component["git"]["branch"]==d["git_branch"] && component["git"]["status"]==String[] || error("component Git binding mismatch")
    proc=component["process"]; receipt_proc=receipt["provenance"]["process"]; wrapper_proc=d["process"]
    proc==receipt_proc && proc==wrapper_proc || error("process identity cross-binding mismatch")
    start=_rfc3339(proc["started_utc"],"process start"); stop=_rfc3339(proc["ended_utc"],"process end"); stop>=start || error("process time order invalid")
    component["environment"]==receipt["environment"] || error("environment cross-binding mismatch")
    component["matrix_identities"]==receipt["matrix_identities"] || error("matrix identity cross-binding mismatch")
    component["timings"]==receipt["timings"] || error("timing cross-binding mismatch")
    component["execution_attestation"]==receipt["execution_attestation"] || error("execution attestation cross-binding mismatch")
    receipt["provenance"]["artifact_sha256"]==d["component_sha256"] || error("receipt artifact hash must bind the component artifact")
    receipt["provenance"]["stdout_sha256"]==d["stdout_sha256"] && receipt["provenance"]["stderr_sha256"]==d["stderr_sha256"] || error("receipt log hash cross-binding mismatch")
    Set(String.(keys(component["comparisons"])))==Set(String.(keys(receipt["comparisons"]))) ||
        error("component comparison key set mismatch")
    comparison_keys=("reference_backend","candidate_backend","matvec_relative_error",
        "hermiticity_bilinear_defect","repeat_relative_spread","pass","vector_sha256",
        "cpu_output_sha256","upstream_output_sha256","candidate_output_sha256")
    for (key,c) in receipt["comparisons"]
        haskey(component["comparisons"],key) || error("component comparison missing")
        raw=component["comparisons"][key]; _exact_keys(raw,comparison_keys,"raw component comparison")
        all(field->_sha(raw[field]),("vector_sha256","cpu_output_sha256","candidate_output_sha256")) ||
            error("raw component comparison hash malformed")
        expected_upstream=receipt["backend_selector"]=="half_csc_cuda" ? "sha256" : "not-executed"
        (expected_upstream=="sha256" ? _sha(raw["upstream_output_sha256"]) : raw["upstream_output_sha256"]==expected_upstream) ||
            error("raw upstream-output evidence mismatch")
        for field in ("reference_backend","candidate_backend","matvec_relative_error","hermiticity_bilinear_defect","repeat_relative_spread","pass")
            raw[field] == c[field] || error("raw comparison cross-binding mismatch")
        end
    end
    component["bilinear_pairs"] isa AbstractDict && Set(String.(keys(component["bilinear_pairs"])))==Set(PHASE2_FIXTURE_IDS) || error("raw bilinear fixture set mismatch")
    for id in PHASE2_FIXTURE_IDS
        pairs=component["bilinear_pairs"][id]
        pairs isa AbstractDict || error("raw bilinear entry malformed")
        _exact_keys(pairs,("pairs",),"raw bilinear entry")
        data=pairs["pairs"]; data isa AbstractVector && length(data)==3 || error("raw bilinear pair count mismatch")
        expected_pairs=(("random-1","random-2"),("random-2","random-3"),("random-3","ones"))
        for (pair,expected) in zip(data,expected_pairs)
            pair isa AbstractDict || error("raw bilinear pair must be an object")
            _exact_keys(pair,("left","right","defect"),"raw bilinear pair")
            (pair["left"],pair["right"])==expected || error("raw bilinear pair identity mismatch")
            pair["defect"] isa Real && !(pair["defect"] isa Bool) && isfinite(pair["defect"]) && pair["defect"]>=0 ||
                error("raw bilinear defect is invalid")
        end
        defect=maximum(Float64(p["defect"]) for p in data)
        for vector in PHASE2_VECTOR_IDS
            component["comparisons"]["$id|$vector"]["hermiticity_bilinear_defect"]==defect || error("raw bilinear defect cross-binding mismatch")
        end
    end
    telemetry=read_strict_json(telemetry_path); telemetry isa AbstractDict || error("telemetry root must be an object")
    selector=Symbol(receipt["backend_selector"])
    if selector === :cpu
        _exact_keys(telemetry,("schema_version","required","samples"),"CPU telemetry")
        telemetry["schema_version"]=="phase2-external-gpu-telemetry-v1" && telemetry["required"]==false && telemetry["samples"]==Any[] || error("CPU telemetry must be explicitly not applicable")
        receipt["memory"]==Dict("external_peak_total_used_mib"=>0.0,"limit_mib"=>7372.8,
            "target_pid_sample_count"=>0,"pass"=>true) || error("CPU receipt memory must be explicitly not applicable")
    else
        _exact_keys(telemetry,("schema_version","required","prelaunch_baseline","baseline","samples","sample_count","peak_total_used_mib","limit_mib","target_pid_sample_count","pass"),"CUDA telemetry")
        telemetry["schema_version"]=="phase2-external-gpu-telemetry-v1" && telemetry["required"]==true || error("CUDA telemetry requirement mismatch")
        samples=telemetry["samples"]; samples isa AbstractVector && telemetry["sample_count"]==length(samples) && length(samples)>=2 || error("CUDA telemetry sample count invalid")
        pid=proc["pid"]; uuid=_normal_uuid(receipt["environment"]["device"]["uuid"]); target_count=0; peak=-Inf
        expected_name=receipt["environment"]["device"]["name"]
        for named in ("prelaunch_baseline","baseline")
            sample=telemetry[named]; sample isa AbstractDict || error("$named must be a telemetry sample")
            _exact_keys(sample,("timestamp_utc","device_uuid","device_name","pid","target_pid_present","total_mib","used_mib","utilization_percent"),"$named telemetry sample")
            _rfc3339(sample["timestamp_utc"],"$named telemetry timestamp")
            _normal_uuid(sample["device_uuid"])==uuid || error("$named telemetry device mismatch")
            sample["device_name"]==expected_name || error("$named telemetry device-name mismatch")
        end
        telemetry["prelaunch_baseline"]["pid"]==0 && telemetry["prelaunch_baseline"]["target_pid_present"]===false ||
            error("prelaunch telemetry identity is invalid")
        telemetry["baseline"]["pid"]==pid && telemetry["baseline"]["target_pid_present"]===true || error("baseline is not PID-bound")
        samples[1]==telemetry["baseline"] || error("first telemetry sample must equal the PID-bound baseline")
        for sample in samples
            _exact_keys(sample,("timestamp_utc","device_uuid","device_name","pid","target_pid_present","total_mib","used_mib","utilization_percent"),"telemetry sample")
            t=_rfc3339(sample["timestamp_utc"],"telemetry timestamp"); start<=t<=stop || error("telemetry timestamp falls outside component process lifetime")
            sample["pid"]==pid && _normal_uuid(sample["device_uuid"])==uuid && sample["device_name"]==expected_name || error("telemetry PID/device binding mismatch")
            all(field->sample[field] isa Real && !(sample[field] isa Bool) && isfinite(sample[field]),
                ("total_mib","used_mib","utilization_percent")) || error("telemetry numeric value invalid")
            sample["total_mib"]>0 && 0<=sample["used_mib"]<=sample["total_mib"] &&
                0<=sample["utilization_percent"]<=100 || error("telemetry numeric range invalid")
            sample["target_pid_present"] isa Bool || error("telemetry target-PID marker must be Boolean")
            peak=max(peak,Float64(sample["used_mib"]))
            if sample["target_pid_present"] === true
                target_count += 1
            end
        end
        telemetry["target_pid_sample_count"]==target_count && telemetry["peak_total_used_mib"]==peak || error("telemetry derived facts mismatch")
        telemetry["limit_mib"]==7372.8 && telemetry["pass"]==(target_count>=1 && peak<=7372.8) || error("telemetry gate mismatch")
        receipt["memory"]["target_pid_sample_count"]==target_count && receipt["memory"]["external_peak_total_used_mib"]==peak && receipt["memory"]["pass"]==telemetry["pass"] || error("receipt telemetry cross-binding mismatch")
    end
    d["status"]==receipt["status"] && d["exit_code"]==0 && receipt["status"]=="computed_unvalidated" || error("formal evidence workload/status/exit gate failed")
    d
end

end # module
