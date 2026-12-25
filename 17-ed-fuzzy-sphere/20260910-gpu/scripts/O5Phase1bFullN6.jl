module O5Phase1bFullN6

"""Fail-closed seven-sector N=6 repeat validation for the ordinary O(5) model.

This module is additive.  It deliberately does not read or write the legacy
O5P8EV2/O5P8OS2 evidence formats or the legacy p8 repeat namespace.
"""

using Dates
using LinearAlgebra
using SHA
using SparseArrays
using UUIDs
using CUDA
using FuzzifiED
using KrylovKit

if isdefined(parentmodule(@__MODULE__), :O5Phase1bBlockLanczos)
    const B = getfield(parentmodule(@__MODULE__), :O5Phase1bBlockLanczos)
else
    include(joinpath(@__DIR__, "O5Phase1bBlockLanczos.jl"))
    const B = O5Phase1bBlockLanczos
end
const C = B.O5Phase1Common

export full_n6_backend_id, full_n6_namespace, full_n6_contract_path,
       require_full_n6_contract, require_phase1b_full_n6_contract, full_n6_sector_contract, full_n6_source_hashes,
       full_n6_binary_identity, full_n6_identity_sha256,
       write_full_n6_evidence, read_full_n6_evidence,
       write_full_n6_oversolve, read_full_n6_oversolve,
       validate_full_n6_child!, validate_full_n6_child_receipt!,
       validate_full_n6_sector_aggregate!, validate_full_n6_aggregate!,
       validate_full_n6_receipt!,
       validate_full_n6_exact_children!, validate_full_n6_comparisons!,
       run_full_n6_child, aggregate_full_n6_sector, aggregate_full_n6_top

const full_n6_backend_id = B.phase1b_backend_id
const full_n6_namespace = B.phase1b_namespace * "/full-n6-repeats-v1"
const FULL_N6_CONTRACT_RELATIVE_PATH = joinpath("docs", "ai", "phase1b-full-n6-repeat-contract.json")
const FULL_N6_CONTRACT_SHA256 = "e32c60170194c9c490398b2d31ba155b15c2f31a04c010e668548b3e190744b7"
const PHASE1_O5_CONTRACT_SHA256 = "fc1c6e6cda1ce2bb6138eda8c2fc4fae971bdfcd3d3e13826e576e720c241c9d"
const FULL_N6_PUBLISHED_MAGIC = UInt8[0x4f,0x35,0x4e,0x36,0x45,0x56,0x31,0x00] # O5N6EV1
const FULL_N6_OVERSOLVE_MAGIC = UInt8[0x4f,0x35,0x4e,0x36,0x4f,0x53,0x31,0x00] # O5N6OS1
const FULL_N6_FORMAT_VERSION = 1
const FULL_N6_ALLOCATION_CEILING = 209_715_200
const FULL_N6_CUDA_STDIO_MODE = "file_redirect_stdin_devnull_no_pipe_v2"
const FULL_N6_SECTOR_ORDER = ("00p","00m","10p","10m","20p","20m","11m")
const FULL_N6_MODES = ("analytic","default_like")
const FULL_N6_IMMUTABLE_HASHES = Dict(
    "phase1-o5-contract.json"=>"fc1c6e6cda1ce2bb6138eda8c2fc4fae971bdfcd3d3e13826e576e720c241c9d",
    "fuzzified_cuda_extension"=>"e758deab83a3d161a14a2c4d1905635b5d26e8411f324678c2ddaac11a0483e8",
    "krylovkit_eigsolve_dispatch"=>"1a9c7c5f7878dbb608072507aa939b696c2505281acf43a6f028d61ed5420142",
    "krylovkit_block_eigensolver"=>"1b4e034b1d33fe25906e28d853794a31099af0c2218dd732ac22319b42cd6a31",
    "krylovkit_block_factorization"=>"221eaac2ade33446befc1e36a76244f42e338ed1cd7fef45f1c846df6935b90c",
    "krylovkit_algorithms_defaults"=>"58fb4eb6f2e53aece9198337f1e87980a7af6e75584d1193500ac45b529f729a",
    "Project.toml"=>"f43fdd7fd660fde435aca7c2e0b72e706eecf6bb7ca6afede44618ca527dcd68",
    "Manifest.toml"=>"a19b97636b1a4fc437668a185938279c230c6d3a880a62f0ffaaeb4b5bc3b819",
    "LocalPreferences.toml"=>"4ac3221a7e12920ffadf9346e0fea07f0db3ed60501fd895d99542fed49911dc")
const FULL_N6_IMMUTABLE_RUNTIME_LABELS = Dict(
    "runtime:phase1_contract"=>FULL_N6_IMMUTABLE_HASHES["phase1-o5-contract.json"],
    "runtime:fuzzified_cuda_extension"=>FULL_N6_IMMUTABLE_HASHES["fuzzified_cuda_extension"],
    "runtime:krylovkit_eigsolve_dispatch"=>FULL_N6_IMMUTABLE_HASHES["krylovkit_eigsolve_dispatch"],
    "runtime:krylovkit_block_eigensolver"=>FULL_N6_IMMUTABLE_HASHES["krylovkit_block_eigensolver"],
    "runtime:krylovkit_block_factorization"=>FULL_N6_IMMUTABLE_HASHES["krylovkit_block_factorization"],
    "runtime:krylovkit_algorithms_defaults"=>FULL_N6_IMMUTABLE_HASHES["krylovkit_algorithms_defaults"],
    "runtime:project"=>FULL_N6_IMMUTABLE_HASHES["Project.toml"],
    "runtime:manifest"=>FULL_N6_IMMUTABLE_HASHES["Manifest.toml"],
    "runtime:local_preferences"=>FULL_N6_IMMUTABLE_HASHES["LocalPreferences.toml"])
const FULL_N6_SOURCE_LABELS = Set(("runtime:adapter","runtime:phase1_common","runtime:phase0_common","runtime:safe_fuzzified_cpu",
    "runtime:phase1_contract","runtime:phase1b_contract","runtime:project","runtime:manifest","runtime:local_preferences",
    "runtime:fuzzified_cuda_extension","runtime:cuda_compilation","runtime:krylovkit_algorithms_defaults","runtime:krylovkit_eigsolve_dispatch",
    "runtime:krylovkit_block_eigensolver","runtime:krylovkit_block_factorization","runtime:full_n6_adapter",
    "runtime:phase1b_full_n6_contract","launcher:scripts\\write_phase1b_full_n6_source_manifest.jl",
    "launcher:scripts\\smoke_phase1b_full_n6_cuda_stdio.jl",
    "launcher:scripts\\validate_o5_phase1b_full_n6_child.jl","launcher:scripts\\validate_o5_phase1b_full_n6_sector_aggregate.jl",
    "launcher:scripts\\validate_o5_phase1b_full_n6_top_aggregate.jl","launcher:scripts\\run_phase1b_full_n6_repeats.ps1",
    "launcher:schemas\\phase1b_full_n6_repeat_child.schema.json","launcher:schemas\\phase1b_full_n6_repeat_child_receipt.schema.json",
    "launcher:schemas\\phase1b_full_n6_repeat_sector_aggregate.schema.json","launcher:schemas\\phase1b_full_n6_repeat_aggregate.schema.json",
    "launcher:schemas\\phase1b_full_n6_repeat_receipt.schema.json"))
const FULL_N6_PAYLOAD_KINDS = ("cpu_published","gpu_published","cpu_raw","gpu_raw","cpu_oversolve","gpu_oversolve")
const FULL_N6_EVIDENCE_LEAVES = Dict(
    "cpu_published"=>"cpu_published.o5n6", "gpu_published"=>"gpu_published.o5n6",
    "cpu_raw"=>"cpu_raw.o5n6", "gpu_raw"=>"gpu_raw.o5n6",
    "cpu_oversolve"=>"cpu_oversolve.o5n6os", "gpu_oversolve"=>"gpu_oversolve.o5n6os")

# CUDA.jl 5.11.3 uses libuv Pipe objects to capture ptxas output.  On the
# approved Windows host those Pipe objects fail with EBADF even when the Julia
# child itself has ordinary file-backed stdout/stderr.  Replace the upstream
# untyped method (rather than adding a narrower overload), give the external
# tool a valid null stdin, and capture its combined output in a temporary file.
@eval CUDA function run_and_collect(cmd)
    cmd isa Base.AbstractCmd || throw(ArgumentError("CUDA external tool command must be an AbstractCmd"))
    path=tempname(cleanup=false)
    try
        open(path,"w+") do io
            process=run(pipeline(ignorestatus(cmd);stdin=devnull,stdout=io,stderr=io);wait=true)
            seekstart(io)
            return process,read(io,String)
        end
    finally
        isfile(path) && rm(path;force=true)
    end
end

const FULL_N6_IDENTITY_FIELDS = (
    "payload_kind","role","N","sector","q1","q2","parity","ry","backend_id","namespace",
    "contract_sha256","phase1_o5_contract_sha256","active_basis_structure_sha256",
    "active_basis_full_sha256","configuration_sha256","hamiltonian_terms_sha256",
    "hamiltonian_matrix_sha256","mode","repeat_index","cuda_uuid","block_size",
    "comparison_state_limit","solve_states","krylovdim","published_state_count")
const FULL_N6_INTEGER_IDENTITY_FIELDS = Set(("N","q1","q2","parity","ry","repeat_index",
    "block_size","comparison_state_limit","solve_states","krylovdim","published_state_count"))

const _SECTOR_ROWS = Dict(
    "00p" => (q1=0,q2=0,parity=0,ry=1,dimension=4450,configuration_count=8772,matrix_nnz=199928,comparison_state_limit=48,solve_states=56,krylovdim=112,
        active_basis_structure_sha256="53a446c81e0bd2e1fb75c394086ec5feba66b11d47bae132f5f5f5be3ae3aad0",active_basis_full_sha256="31289097c5827014024c5044b28376cc7cd7f1f215bb5a7b7137d102b8c37865",configuration_sha256="cf05ecd57e229e1e516789d4aafaedc7af2d470dbcf52d49b8ba60d276148cd9",hamiltonian_terms_sha256="3d65991717afb72b1f6bee623574097dd7b37dfa72b5545c67b170ebea598871",hamiltonian_matrix_sha256="e810d916bf12e11f5f08cfb7e003135389aac9320266b477a324d8ccb78a6462"),
    "00m" => (q1=0,q2=0,parity=0,ry=-1,dimension=4322,configuration_count=8772,matrix_nnz=194828,comparison_state_limit=96,solve_states=104,krylovdim=208,
        active_basis_structure_sha256="0a364b78fa0868a10b4f426297ddee72f5952de15e9d0bb0305e0879399c8618",active_basis_full_sha256="2a7df616edb9cd104c79bb0c3f549620a8fc4e6e33f9de7e96c26161ec534beb",configuration_sha256="cf05ecd57e229e1e516789d4aafaedc7af2d470dbcf52d49b8ba60d276148cd9",hamiltonian_terms_sha256="3d65991717afb72b1f6bee623574097dd7b37dfa72b5545c67b170ebea598871",hamiltonian_matrix_sha256="7cf16fb1e8807b7b2c392f935bd0cc7236512f49dd41a008f116fa2d07f8ea2e"),
    "10p" => (q1=1,q2=0,parity=1,ry=1,dimension=3221,configuration_count=6442,matrix_nnz=142349,comparison_state_limit=48,solve_states=56,krylovdim=112,
        active_basis_structure_sha256="ba3b86502bc84189adfaa9b1f9fa47567761decc904e44e1d8c4c2c085bd1313",active_basis_full_sha256="02b6bfcb879342087a5abc6bcd0ee7ad28e45552cf797a31bd5b1e67287c1525",configuration_sha256="ed009d688b04bc054c9e7c1e48af49da7234cab19b0e3cc7ea10be8a72b12b3d",hamiltonian_terms_sha256="3d65991717afb72b1f6bee623574097dd7b37dfa72b5545c67b170ebea598871",hamiltonian_matrix_sha256="92b01c46557783ef5efb83ef4d5652295e3a7bf15987a959128aa3c75b955f28"),
    "10m" => (q1=1,q2=0,parity=1,ry=-1,dimension=3221,configuration_count=6442,matrix_nnz=142349,comparison_state_limit=48,solve_states=56,krylovdim=112,
        active_basis_structure_sha256="ba3b86502bc84189adfaa9b1f9fa47567761decc904e44e1d8c4c2c085bd1313",active_basis_full_sha256="e0a2825a0a64cb362b723004b57b43d6c779e472f1cd2f3fcb978dad89bb550c",configuration_sha256="ed009d688b04bc054c9e7c1e48af49da7234cab19b0e3cc7ea10be8a72b12b3d",hamiltonian_terms_sha256="3d65991717afb72b1f6bee623574097dd7b37dfa72b5545c67b170ebea598871",hamiltonian_matrix_sha256="28fcbe45f69d7c1cbc65da4e373c93f9f4f46838c01480d489538dab095b23ae"),
    "20p" => (q1=2,q2=0,parity=0,ry=1,dimension=1658,configuration_count=3235,matrix_nnz=61056,comparison_state_limit=48,solve_states=56,krylovdim=112,
        active_basis_structure_sha256="75918259e117a9ccef07350ba1bab065a624e492938ded37f99d1e227a6a4f96",active_basis_full_sha256="235c97b5e28d9472117e369d9ee53d80f368c143c086dfa8548f90eba6e2b9e1",configuration_sha256="890d4336ef2f07bc40da5d8311d22a04e516a64857d6a848de261e905381a9d7",hamiltonian_terms_sha256="3d65991717afb72b1f6bee623574097dd7b37dfa72b5545c67b170ebea598871",hamiltonian_matrix_sha256="6ece3103c8653147c61be482c82a3f6cf5fc78d11405f62d93bde7c779d4a1d3"),
    "20m" => (q1=2,q2=0,parity=0,ry=-1,dimension=1577,configuration_count=3235,matrix_nnz=58175,comparison_state_limit=48,solve_states=56,krylovdim=112,
        active_basis_structure_sha256="bca970bf85f059a9d3c3e5e6fe0ffdb329e74943ae570643dbbf4af17604b1e9",active_basis_full_sha256="1c5e4b86850df7e9308e6fb3bdec2f7870b08f81f645a542664c77653d776128",configuration_sha256="890d4336ef2f07bc40da5d8311d22a04e516a64857d6a848de261e905381a9d7",hamiltonian_terms_sha256="3d65991717afb72b1f6bee623574097dd7b37dfa72b5545c67b170ebea598871",hamiltonian_matrix_sha256="779ad5988ce277934c1425a906690f8c84c131aac7ceabc864f5548b15fea986"),
    "11m" => (q1=1,q2=1,parity=0,ry=-1,dimension=2676,configuration_count=5352,matrix_nnz=111244,comparison_state_limit=24,solve_states=32,krylovdim=64,
        active_basis_structure_sha256="cfa127f201d73a54613c9f4e7fe5ae1b4bae4e5989a8f8035bf1264aac1c9d78",active_basis_full_sha256="382ef5127537355a208b32abc4e63672dab0d3197fd2626432a976e49928c174",configuration_sha256="3c335f93902fb707c8936c435fa417c36364866895c8a81ae479265ec5c0286d",hamiltonian_terms_sha256="3d65991717afb72b1f6bee623574097dd7b37dfa72b5545c67b170ebea598871",hamiltonian_matrix_sha256="a9ea16d5da18f71154debba2e70cad78459368d13482f6b4473d738e4808573c"))

full_n6_contract_path() = normpath(joinpath(@__DIR__, "..", FULL_N6_CONTRACT_RELATIVE_PATH))
_sha(s) = s isa AbstractString && occursin(r"^[0-9a-f]{64}$", s)
_int(x) = typeof(x) === Int
_posint(x) = _int(x) && x > 0
_exact(d, keys, label) = (d isa AbstractDict && Set(String.(Base.keys(d))) == Set(keys)) || error("$label keys do not exactly match contract")
_strict_equal(a,b) = B._strict_json_equal(a,b)
_expect(d,k,v,label) = (haskey(d,k) && _strict_equal(d[k],v)) || error("$label field $k mismatch")

function require_full_n6_contract(; path::AbstractString=full_n6_contract_path(),
    expected_sha256::AbstractString=get(ENV,"FULLN6_CONTRACT_SHA256",FULL_N6_CONTRACT_SHA256))
    isfile(path) || error("full-N6 contract missing: $path")
    digest=C.sha256_file(path)
    digest == FULL_N6_CONTRACT_SHA256 || error("full-N6 contract is not the frozen v1 byte sequence")
    isempty(expected_sha256) || digest == lowercase(expected_sha256) || error("full-N6 contract SHA-256 mismatch")
    d=B.parse_phase1b_json(read(path,String)); d isa AbstractDict || error("full-N6 contract root must be object")
    _exact(d,("schema_version","status","scope_id","phase","N","backend_id","namespace","block_size","modes","independent_process_repeats_per_mode","sector_order","sectors","solver","complete_prefix","numerical_gates","exact_sets","binary_evidence","memory_and_device_gates","provenance_gates","immutable_hashes","json_and_receipt_gates","path_gates","cache_and_scope_policy"),"full-N6 contract")
    for (k,v) in (("schema_version","phase1b-full-n6-repeat-contract-v1"),("status","frozen_numerical_validation_input"),("scope_id","o5-vector-highest-weight-v1"),("N",6),("backend_id",full_n6_backend_id),("namespace",full_n6_namespace),("block_size",8),("independent_process_repeats_per_mode",3)); _expect(d,k,v,"full-N6 contract") end
    _strict_equal(d["immutable_hashes"],FULL_N6_IMMUTABLE_HASHES) || error("full-N6 immutable source hashes differ from the compiled contract")
    _strict_equal(d["modes"],Any["analytic","default_like"]) || error("full-N6 modes mismatch")
    _strict_equal(d["sector_order"],Any[FULL_N6_SECTOR_ORDER...]) || error("full-N6 sector order mismatch")
    length(d["sectors"])==7 || error("full-N6 contract must contain seven sectors")
    for s in d["sectors"]
        s isa AbstractDict || error("full-N6 sector entry malformed"); tag=get(s,"tag",nothing); tag in FULL_N6_SECTOR_ORDER || error("unknown full-N6 sector")
        row=_SECTOR_ROWS[tag]
        for (key,value) in (("N",6),("q1",row.q1),("q2",row.q2),("parity",row.parity),("ry",row.ry),("dimension",row.dimension),("configuration_count",row.configuration_count),("matrix_nnz",row.matrix_nnz),("comparison_state_limit",row.comparison_state_limit),("solve_states",row.solve_states),("krylovdim",row.krylovdim),("active_basis_structure_sha256",row.active_basis_structure_sha256),("active_basis_full_sha256",row.active_basis_full_sha256),("configuration_sha256",row.configuration_sha256),("hamiltonian_terms_sha256",row.hamiltonian_terms_sha256),("hamiltonian_matrix_sha256",row.hamiltonian_matrix_sha256));
            key in ("q1","q2","parity","ry") ? _expect(s["quantum_numbers"],key,value,"full-N6 $tag quantum numbers") : _expect(s,key,value,"full-N6 $tag sector")
        end
    end
    C.sha256_file(C.contract_path()) == PHASE1_O5_CONTRACT_SHA256 || error("Phase-1 O(5) contract SHA mismatch")
    digest
end

const require_phase1b_full_n6_contract = require_full_n6_contract

function full_n6_sector_contract(tag::AbstractString)
    require_full_n6_contract(); haskey(_SECTOR_ROWS,String(tag)) || error("unknown full-N6 sector: $tag")
    row=_SECTOR_ROWS[String(tag)]
    Dict("N"=>6,"sector"=>String(tag),"q1"=>row.q1,"q2"=>row.q2,"parity"=>row.parity,"ry"=>row.ry,
        "dimension"=>row.dimension,"configuration_count"=>row.configuration_count,"matrix_nnz"=>row.matrix_nnz,
        "comparison_state_limit"=>row.comparison_state_limit,"solve_states"=>row.solve_states,"krylovdim"=>row.krylovdim,
        "active_basis_structure_sha256"=>row.active_basis_structure_sha256,"active_basis_full_sha256"=>row.active_basis_full_sha256,
        "configuration_sha256"=>row.configuration_sha256,"hamiltonian_terms_sha256"=>row.hamiltonian_terms_sha256,
        "hamiltonian_matrix_sha256"=>row.hamiltonian_matrix_sha256)
end

function full_n6_source_hashes()
    sources=B._source_hashes()
    pop!(sources,"phase1b_repeat_contract",nothing)
    cuda_compilation=joinpath(dirname(pathof(CUDA)),"compiler","compilation.jl")
    sources["cuda_compilation"]=Dict("path"=>cuda_compilation,"sha256"=>C.sha256_file(cuda_compilation))
    sources["full_n6_adapter"]=Dict("path"=>@__FILE__,"sha256"=>C.sha256_file(@__FILE__))
    sources["phase1b_full_n6_contract"]=Dict("path"=>full_n6_contract_path(),"sha256"=>C.sha256_file(full_n6_contract_path()))
    runtime=Dict("runtime:"*String(k)=>v["sha256"] for (k,v) in sources)
    for (label,digest) in FULL_N6_IMMUTABLE_RUNTIME_LABELS
        get(runtime,label,nothing)==digest || error("frozen immutable source hash mismatch: $label")
    end
    sources
end

function _verified_source_manifest()
    path=get(ENV,"FULLN6_SOURCE_MANIFEST_PATH",""); expected=get(ENV,"FULLN6_SOURCE_MANIFEST_SHA256","")
    isempty(path) && error("FULLN6_SOURCE_MANIFEST_PATH is required"); _sha(expected) || error("FULLN6 source-manifest SHA malformed")
    isfile(path) && C.sha256_file(path)==expected || error("FULLN6 source-manifest hash mismatch")
    m=B.parse_phase1b_json(read(path,String)); _exact(m,("schema_version","entries"),"FULLN6 source manifest")
    _expect(m,"schema_version","phase1b-full-n6-source-manifest-v1","FULLN6 source manifest")
    entries=m["entries"]; entries isa AbstractVector && !isempty(entries) || error("FULLN6 source manifest entries missing")
    labels=String[]
    for e in entries
        _exact(e,("label","path","sha256"),"FULLN6 source entry")
        all(haskey(e,k) && e[k] isa AbstractString && !isempty(e[k]) for k in ("label","path","sha256")) || error("FULLN6 source entry malformed")
        _sha(e["sha256"]) || error("FULLN6 source SHA malformed"); isfile(e["path"]) || error("FULLN6 source missing")
        C.sha256_file(e["path"])==e["sha256"] || error("FULLN6 source changed after launcher manifest")
        push!(labels,e["label"])
    end
    length(unique(labels))==length(labels) || error("FULLN6 source labels duplicated")
    Set(labels)==FULL_N6_SOURCE_LABELS || error("FULLN6 source manifest labels differ from exact launcher set")
    bylabel=Dict(e["label"]=>e["sha256"] for e in entries)
    for (label,digest) in FULL_N6_IMMUTABLE_RUNTIME_LABELS
        bylabel[label]==digest || error("FULLN6 immutable source hash mismatch: $label")
    end
    m
end

function _sector_spec(tag::String)
    matches=filter(s->s.tag==tag,C.COARSE_SECTORS); length(matches)==1 || error("sector $tag is not uniquely declared")
    only(matches)
end

function _assert_sector_identity!(actual::AbstractDict, tag::String)
    expected=full_n6_sector_contract(tag); _exact(actual,keys(expected),"full-N6 input identity")
    _strict_equal(actual,expected) || error("full-N6 input identity differs from frozen sector $tag")
    actual
end

function _build_independent_sector(tag::String)
    s=full_n6_sector_contract(tag); spec=_sector_spec(tag)
    cpu=C.build_o5_sector(6,spec); gpu=C.build_o5_sector(6,spec)
    cb,gb=C.active_basis_fingerprint(cpu.basis),C.active_basis_fingerprint(gpu.basis)
    C.active_basis_exact_equal(cpu.basis,gpu.basis) || error("independently rebuilt $tag basis arrays differ")
    cb == gb || error("independently rebuilt $tag basis fingerprints differ")
    A=SparseMatrixCSC{Float64,Int64}(SparseMatrixCSC(cpu.hmat)); G=SparseMatrixCSC{Float64,Int64}(SparseMatrixCSC(gpu.hmat))
    issymmetric(A) || error("independently rebuilt $tag CPU Hamiltonian is not exactly symmetric")
    issymmetric(G) || error("independently rebuilt $tag GPU-reference Hamiltonian is not exactly symmetric")
    A==G || error("independently rebuilt $tag Hamiltonians differ")
    actual=Dict("N"=>6,"sector"=>tag,"q1"=>spec.q1,"q2"=>spec.q2,"parity"=>spec.parity,"ry"=>spec.ry,
        "dimension"=>size(A,1),"configuration_count"=>cb.configuration_count,"matrix_nnz"=>nnz(A),
        "comparison_state_limit"=>s["comparison_state_limit"],"solve_states"=>s["solve_states"],"krylovdim"=>s["krylovdim"],
        "active_basis_structure_sha256"=>cb.structure_sha256,"active_basis_full_sha256"=>cb.full_active_sha256,
        "configuration_sha256"=>cb.configuration_sha256,"hamiltonian_terms_sha256"=>C.terms_sha256(cpu.hterms),
        "hamiltonian_matrix_sha256"=>C.sparse_matrix_sha256(A))
    _assert_sector_identity!(actual,tag)
    cpu,A,actual
end

function _normal_uuid(value::AbstractString)
    u=lowercase(String(value)); startswith(u,"gpu-") && (u=u[5:end])
    occursin(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$",u) || error("CUDA UUID malformed")
    u
end

function _normal_invocation_uuid(value::AbstractString)
    u=lowercase(String(value)); try UUID(u) catch; error("invocation UUID malformed") end; u
end

function _path_components(path::AbstractString)
    p=abspath(path); out=String[]
    while true
        push!(out,p); q=dirname(p); q==p && break; p=q
    end
    out
end

function _is_reparse_point(path::AbstractString)
    Sys.iswindows() || return false
    wide=transcode(UInt16,abspath(path)*"\0")
    attributes=GC.@preserve wide ccall((:GetFileAttributesW,"kernel32"),UInt32,(Ptr{UInt16},),pointer(wide))
    attributes==typemax(UInt32) && error("GetFileAttributesW failed for evidence path: $path")
    (attributes & UInt32(0x400)) != 0
end

function _real_direct_path(run_root::AbstractString, path::AbstractString, components::Vector{String}; leaf::Union{Nothing,String}=nothing)
    ispath(run_root) && ispath(path) || error("evidence path does not exist")
    any(p->islink(p) || _is_reparse_point(p),_path_components(path)) && error("symlink or reparse-point evidence path prohibited")
    rr=realpath(run_root); expected=normpath(joinpath(rr,components...)); actual=realpath(path)
    actual==expected || error("evidence path is not the expected direct run-root path")
    leaf===nothing || basename(actual)==leaf || error("unexpected evidence leaf")
    actual
end

function full_n6_binary_identity(; payload_kind::AbstractString, role::AbstractString,
    sector::AbstractString, mode::AbstractString, repeat_index::Integer, cuda_uuid::AbstractString,
    published_state_count::Integer, contract_sha256::AbstractString=require_full_n6_contract(),
    phase1_o5_contract_sha256::AbstractString=PHASE1_O5_CONTRACT_SHA256)
    payload_kind in FULL_N6_PAYLOAD_KINDS || error("full-N6 payload kind mismatch")
    role in ("cpu","gpu") || error("full-N6 binary role mismatch")
    startswith(payload_kind,role*"_") || error("full-N6 payload role/kind mismatch")
    sector in FULL_N6_SECTOR_ORDER || error("full-N6 binary sector mismatch")
    mode in FULL_N6_MODES && repeat_index in 1:3 || error("full-N6 binary repeat identity mismatch")
    _sha(contract_sha256) && contract_sha256==FULL_N6_CONTRACT_SHA256 || error("full-N6 binary contract hash mismatch")
    phase1_o5_contract_sha256==PHASE1_O5_CONTRACT_SHA256 || error("full-N6 binary Phase-1 hash mismatch")
    s=full_n6_sector_contract(sector); 1 <= published_state_count <= s["comparison_state_limit"] || error("full-N6 published count invalid")
    id=Dict{String,Any}("payload_kind"=>String(payload_kind),"role"=>String(role),"N"=>6,"sector"=>String(sector),
        "q1"=>s["q1"],"q2"=>s["q2"],"parity"=>s["parity"],"ry"=>s["ry"],"backend_id"=>full_n6_backend_id,
        "namespace"=>full_n6_namespace,"contract_sha256"=>String(contract_sha256),"phase1_o5_contract_sha256"=>String(phase1_o5_contract_sha256),
        "active_basis_structure_sha256"=>s["active_basis_structure_sha256"],"active_basis_full_sha256"=>s["active_basis_full_sha256"],
        "configuration_sha256"=>s["configuration_sha256"],"hamiltonian_terms_sha256"=>s["hamiltonian_terms_sha256"],
        "hamiltonian_matrix_sha256"=>s["hamiltonian_matrix_sha256"],"mode"=>String(mode),"repeat_index"=>Int(repeat_index),
        "cuda_uuid"=>_normal_uuid(cuda_uuid),"block_size"=>8,"comparison_state_limit"=>s["comparison_state_limit"],
        "solve_states"=>s["solve_states"],"krylovdim"=>s["krylovdim"],"published_state_count"=>Int(published_state_count))
    _exact(id,FULL_N6_IDENTITY_FIELDS,"full-N6 binary identity"); id
end

function full_n6_identity_sha256(id::AbstractDict)
    bytes2hex(sha256(_identity_block(id)))
end

function _validate_binary_identity!(id::AbstractDict)
    _exact(id,FULL_N6_IDENTITY_FIELDS,"full-N6 binary identity")
    for key in FULL_N6_IDENTITY_FIELDS
        key in FULL_N6_INTEGER_IDENTITY_FIELDS ? (_int(id[key]) || error("full-N6 integer identity field malformed: $key")) : (id[key] isa AbstractString || error("full-N6 string identity field malformed: $key"))
    end
    expected=full_n6_binary_identity(;payload_kind=id["payload_kind"],role=id["role"],sector=id["sector"],mode=id["mode"],repeat_index=id["repeat_index"],cuda_uuid=id["cuda_uuid"],published_state_count=id["published_state_count"],contract_sha256=id["contract_sha256"],phase1_o5_contract_sha256=id["phase1_o5_contract_sha256"])
    _strict_equal(id,expected) || error("full-N6 binary identity is not canonical")
    id
end

function _identity_block(id::AbstractDict)
    _validate_binary_identity!(id)
    io=IOBuffer(); write(io,Int64(length(FULL_N6_IDENTITY_FIELDS)))
    for key in FULL_N6_IDENTITY_FIELDS
        namebytes=Vector{UInt8}(codeunits(key)); write(io,Int64(length(namebytes))); write(io,namebytes)
        if key in FULL_N6_INTEGER_IDENTITY_FIELDS
            write(io,Int64(2),Int64(8),Int64(id[key]))
        else
            bytes=Vector{UInt8}(codeunits(id[key])); 1 <= length(bytes) <= 1024 || error("full-N6 identity string length invalid")
            write(io,Int64(1),Int64(length(bytes))); write(io,bytes)
        end
    end
    take!(io)
end

function _write_binary_identity(io,id::AbstractDict)
    block=_identity_block(id); write(io,Int64(length(block))); write(io,block)
    write(io,Vector{UInt8}(codeunits(full_n6_identity_sha256(id))))
end

function _read_binary_identity(io)
    block_length=read(io,Int64); 1 <= block_length <= 65536 || error("full-N6 identity block length invalid")
    block=Vector{UInt8}(undef,Int(block_length)); read!(io,block); bio=IOBuffer(block)
    read(bio,Int64)==length(FULL_N6_IDENTITY_FIELDS) || error("full-N6 identity field count mismatch")
    id=Dict{String,Any}()
    for key in FULL_N6_IDENTITY_FIELDS
        namen=read(bio,Int64); namen==ncodeunits(key) || error("full-N6 identity field-name length mismatch")
        namebytes=Vector{UInt8}(undef,Int(namen)); read!(bio,namebytes); String(namebytes)==key || error("full-N6 identity field order/name mismatch")
        typetag=read(bio,Int64); valuelen=read(bio,Int64)
        if key in FULL_N6_INTEGER_IDENTITY_FIELDS
            typetag==2 && valuelen==8 || error("full-N6 integer identity encoding mismatch")
            id[key]=Int(read(bio,Int64))
        else
            typetag==1 || error("full-N6 string identity encoding mismatch"); n=valuelen; 1 <= n <= 1024 || error("full-N6 identity string length invalid")
            bytes=Vector{UInt8}(undef,Int(n)); read!(bio,bytes); id[key]=try String(bytes) catch; error("full-N6 identity UTF-8 malformed") end
        end
    end
    eof(bio) || error("full-N6 identity block has trailing bytes")
    digestbytes=Vector{UInt8}(undef,64); read!(io,digestbytes); digest=String(digestbytes)
    _sha(digest) && digest==full_n6_identity_sha256(id) || error("full-N6 binary identity digest mismatch")
    _validate_binary_identity!(id); id["identity_sha256"]=digest; id
end

function _expect_binary_identity!(actual::AbstractDict, expected::AbstractDict)
    stripped=Dict(k=>actual[k] for k in FULL_N6_IDENTITY_FIELDS)
    _strict_equal(stripped,expected) || error("full-N6 binary identity binding mismatch")
    actual
end

function _evidence_summary(path,format,id,digest,dim,count)
    Dict("path"=>basename(path),"file_sha256"=>C.sha256_file(path),"byte_count"=>filesize(path),"payload_sha256"=>digest,
        "dimension"=>Int(dim),"count"=>Int(count),"format"=>format,"format_version"=>1,
        "identity_digest"=>full_n6_identity_sha256(id),"identity"=>copy(id))
end

function _convergence_payload(info,dim::Int,count::Int)
    info isa AbstractDict || error("raw O5N6EV1 requires full ConvergenceInfo")
    _exact(info,("converged","numiter","numops","normres","residual_vectors"),"full ConvergenceInfo")
    all(_int(info[k]) && info[k]>=0 for k in ("converged","numiter","numops")) || error("ConvergenceInfo integer field malformed")
    info["converged"] >= count || error("ConvergenceInfo converged count is smaller than raw payload")
    normres=Float64.(info["normres"]); residuals=Matrix{Float64}(info["residual_vectors"])
    length(normres)==count && size(residuals)==(dim,count) || error("ConvergenceInfo residual shape mismatch")
    all(isfinite,normres) && all(isfinite,residuals) || error("ConvergenceInfo residual contains nonfinite data")
    residual_norms=[norm(view(residuals,:,j)) for j in 1:count]
    all(isapprox(residual_norms[j],normres[j];rtol=1e-7,atol=1e-12) for j in 1:count) || error("ConvergenceInfo residual/normres mismatch")
    Dict("converged"=>Int(info["converged"]),"numiter"=>Int(info["numiter"]),"numops"=>Int(info["numops"]),
        "normres"=>normres,"residual_vectors"=>residuals)
end

function _ev_payload_sha(values,vectors,convergence)
    io=IOBuffer(); write(io,Int64(size(vectors,1)),Int64(length(values))); write(io,values); write(io,vectors)
    if convergence !== nothing
        write(io,Int64(convergence["converged"]),Int64(convergence["numiter"]),Int64(convergence["numops"]),Int64(length(convergence["normres"])))
        write(io,convergence["normres"]); write(io,Int64(size(convergence["residual_vectors"],2))); write(io,convergence["residual_vectors"])
    end
    bytes2hex(sha256(take!(io)))
end

function _convergence_summary(convergence)
    convergence===nothing && return nothing
    residuals=convergence["residual_vectors"]
    Dict("converged"=>convergence["converged"],"numiter"=>convergence["numiter"],"numops"=>convergence["numops"],
        "normres"=>convergence["normres"],"residual_count"=>size(residuals,2),
        "residual_payload_sha256"=>bytes2hex(sha256(reinterpret(UInt8,vec(residuals)))))
end

function _convergence_report(convergence)
    Dict("converged"=>convergence["converged"],"numiter"=>convergence["numiter"],"numops"=>convergence["numops"],
        "normres"=>convergence["normres"])
end

function write_full_n6_evidence(path::AbstractString, values::AbstractVector{Float64}, vectors::AbstractMatrix{Float64};
    payload_kind::AbstractString, role::AbstractString, sector::AbstractString, mode::AbstractString,
    repeat_index::Integer, cuda_uuid::AbstractString, published_state_count::Integer,
    contract_sha256::AbstractString=require_full_n6_contract(), phase1_o5_contract_sha256::AbstractString=PHASE1_O5_CONTRACT_SHA256,
    convergence_info=nothing)
    Base.ENDIAN_BOM == 0x04030201 || error("O5N6EV1 requires little endian")
    payload_kind in ("cpu_published","gpu_published","cpu_raw","gpu_raw") || error("O5N6EV1 payload kind invalid")
    C.finite_eigensystem!(values,vectors); dim,count=size(vectors); s=full_n6_sector_contract(sector)
    dim==s["dimension"] && count==length(values) || error("O5N6EV1 dimensions differ from frozen sector")
    raw=endswith(payload_kind,"_raw")
    if endswith(payload_kind,"published")
        count==published_state_count || error("published O5N6EV1 count mismatch")
    else
        s["solve_states"] <= count <= 256 || error("raw O5N6EV1 count outside contract")
    end
    conv=raw ? _convergence_payload(convergence_info,dim,count) : (convergence_info===nothing ? nothing : error("published O5N6EV1 must not contain ConvergenceInfo"))
    id=full_n6_binary_identity(;payload_kind,role,sector,mode,repeat_index,cuda_uuid,published_state_count,contract_sha256,phase1_o5_contract_sha256)
    digest=_ev_payload_sha(values,vectors,conv); mkpath(dirname(path))
    open(path,"w") do io
        write(io,FULL_N6_PUBLISHED_MAGIC); write(io,Int64(FULL_N6_FORMAT_VERSION),Int64(dim),Int64(count)); _write_binary_identity(io,id)
        write(io,Vector{UInt8}(codeunits(digest))); write(io,values); write(io,vectors)
        if conv !== nothing
            write(io,Int64(conv["converged"]),Int64(conv["numiter"]),Int64(conv["numops"]),Int64(length(conv["normres"]))); write(io,conv["normres"])
            write(io,Int64(size(conv["residual_vectors"],2))); write(io,conv["residual_vectors"])
        end
    end
    merge(_evidence_summary(path,"O5N6EV1",id,digest,dim,count),Dict("convergence_info"=>_convergence_summary(conv)))
end

function read_full_n6_evidence(path::AbstractString; expected_identity::AbstractDict, expected_file_sha256::AbstractString="")
    isfile(path) || error("O5N6EV1 evidence missing: $path")
    isempty(expected_file_sha256) || (_sha(expected_file_sha256) && C.sha256_file(path)==expected_file_sha256) || error("O5N6EV1 file hash mismatch")
    open(path,"r") do io
        magic=Vector{UInt8}(undef,8); read!(io,magic); magic==FULL_N6_PUBLISHED_MAGIC || error("O5N6EV1 magic mismatch")
        version,dim,count=read(io,Int64),read(io,Int64),read(io,Int64); version==1 || error("O5N6EV1 version mismatch")
        id=_read_binary_identity(io); _expect_binary_identity!(id,expected_identity); s=full_n6_sector_contract(id["sector"])
        dim==s["dimension"] || error("O5N6EV1 frozen dimension mismatch")
        if endswith(id["payload_kind"],"published")
            count==id["published_state_count"] || error("O5N6EV1 published count mismatch")
        else
            s["solve_states"] <= count <= 256 || error("O5N6EV1 raw count outside contract")
        end
        count <= dim || error("O5N6EV1 state count exceeds dimension")
        payload_bytes=Base.checked_mul(Base.checked_mul(Int(dim),Int(count)),sizeof(Float64))
        raw=endswith(id["payload_kind"],"_raw")
        convergence_bytes=raw ? Base.checked_add(40,Base.checked_add(Base.checked_mul(Int(count),8),payload_bytes)) : 0
        allocated=Base.checked_add(payload_bytes,Base.checked_add(Base.checked_mul(Int(count),8),convergence_bytes))
        allocated <= FULL_N6_ALLOCATION_CEILING || error("O5N6EV1 allocation ceiling exceeded")
        expected_length=Base.checked_add(position(io),Base.checked_add(64,allocated))
        filesize(path)==expected_length || error("O5N6EV1 exact byte length mismatch")
        digestbytes=Vector{UInt8}(undef,64); read!(io,digestbytes); digest=String(digestbytes); _sha(digest) || error("O5N6EV1 payload SHA malformed")
        values=Vector{Float64}(undef,Int(count)); vectors=Matrix{Float64}(undef,Int(dim),Int(count)); read!(io,values); read!(io,vectors)
        convergence=nothing
        if raw
            converged,numiter,numops,normcount=read(io,Int64),read(io,Int64),read(io,Int64),read(io,Int64)
            normcount==count || error("O5N6EV1 normres count mismatch"); normres=Vector{Float64}(undef,Int(count)); read!(io,normres)
            residual_count=read(io,Int64); residual_count==count || error("O5N6EV1 residual count mismatch")
            residuals=Matrix{Float64}(undef,Int(dim),Int(count)); read!(io,residuals)
            convergence=_convergence_payload(Dict("converged"=>Int(converged),"numiter"=>Int(numiter),"numops"=>Int(numops),"normres"=>normres,"residual_vectors"=>residuals),Int(dim),Int(count))
        end
        eof(io) || error("O5N6EV1 trailing bytes")
        C.finite_eigensystem!(values,vectors); _ev_payload_sha(values,vectors,convergence)==digest || error("O5N6EV1 payload hash mismatch")
        merge(_evidence_summary(path,"O5N6EV1",Dict(k=>id[k] for k in FULL_N6_IDENTITY_FIELDS),digest,dim,count),Dict("values"=>values,"vectors"=>vectors,"convergence_info"=>_convergence_summary(convergence),"_convergence"=>convergence))
    end
end

function _os_payload_sha(values)
    io=IOBuffer(); write(io,Int64(length(values))); write(io,values); bytes2hex(sha256(take!(io)))
end

function write_full_n6_oversolve(path::AbstractString, values::AbstractVector{Float64}; payload_kind::AbstractString,
    role::AbstractString, sector::AbstractString, mode::AbstractString, repeat_index::Integer,
    cuda_uuid::AbstractString, published_state_count::Integer, contract_sha256::AbstractString=require_full_n6_contract(),
    phase1_o5_contract_sha256::AbstractString=PHASE1_O5_CONTRACT_SHA256)
    Base.ENDIAN_BOM == 0x04030201 || error("O5N6OS1 requires little endian")
    payload_kind in ("cpu_oversolve","gpu_oversolve") || error("O5N6OS1 payload kind invalid")
    s=full_n6_sector_contract(sector); all(isfinite,values) && s["solve_states"] <= length(values) <= 256 || error("O5N6OS1 count/data invalid")
    id=full_n6_binary_identity(;payload_kind,role,sector,mode,repeat_index,cuda_uuid,published_state_count,contract_sha256,phase1_o5_contract_sha256)
    digest=_os_payload_sha(values); mkpath(dirname(path))
    open(path,"w") do io
        write(io,FULL_N6_OVERSOLVE_MAGIC); write(io,Int64(FULL_N6_FORMAT_VERSION),Int64(length(values))); _write_binary_identity(io,id)
        write(io,Vector{UInt8}(codeunits(digest))); write(io,values)
    end
    merge(_evidence_summary(path,"O5N6OS1",id,digest,s["dimension"],length(values)),Dict("convergence_info"=>nothing))
end

function read_full_n6_oversolve(path::AbstractString; expected_identity::AbstractDict, expected_file_sha256::AbstractString="")
    isfile(path) || error("O5N6OS1 evidence missing: $path")
    isempty(expected_file_sha256) || (_sha(expected_file_sha256) && C.sha256_file(path)==expected_file_sha256) || error("O5N6OS1 file hash mismatch")
    open(path,"r") do io
        magic=Vector{UInt8}(undef,8); read!(io,magic); magic==FULL_N6_OVERSOLVE_MAGIC || error("O5N6OS1 magic mismatch")
        version,count=read(io,Int64),read(io,Int64); version==1 || error("O5N6OS1 version mismatch")
        id=_read_binary_identity(io); _expect_binary_identity!(id,expected_identity); s=full_n6_sector_contract(id["sector"])
        s["solve_states"] <= count <= 256 || error("O5N6OS1 count outside contract")
        values_bytes=Base.checked_mul(Int(count),8); values_bytes <= FULL_N6_ALLOCATION_CEILING || error("O5N6OS1 allocation ceiling exceeded")
        filesize(path)==Base.checked_add(position(io),Base.checked_add(64,values_bytes)) || error("O5N6OS1 exact byte length mismatch")
        digestbytes=Vector{UInt8}(undef,64); read!(io,digestbytes); digest=String(digestbytes); _sha(digest) || error("O5N6OS1 payload SHA malformed")
        values=Vector{Float64}(undef,Int(count)); read!(io,values); eof(io) || error("O5N6OS1 trailing bytes")
        all(isfinite,values) && _os_payload_sha(values)==digest || error("O5N6OS1 payload/hash invalid")
        merge(_evidence_summary(path,"O5N6OS1",Dict(k=>id[k] for k in FULL_N6_IDENTITY_FIELDS),digest,s["dimension"],count),Dict("values"=>values,"convergence_info"=>nothing))
    end
end

function _process_memory()
    if Sys.iswindows()
        bytes=Vector{UInt8}(undef,80); fill!(bytes,0x00); unsafe_store!(Ptr{UInt32}(pointer(bytes)),UInt32(length(bytes)))
        ok=GC.@preserve bytes ccall((:GetProcessMemoryInfo,"psapi"),Int32,(Ptr{Cvoid},Ptr{UInt8},UInt32),ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},()),pointer(bytes),UInt32(length(bytes)))
        ok != 0 || error("GetProcessMemoryInfo failed")
        peak=unsafe_load(Ptr{UInt64}(pointer(bytes)+8)); current=unsafe_load(Ptr{UInt64}(pointer(bytes)+16))
        return Int(current),Int(peak)
    end
    peak=Int(Sys.maxrss()); peak,peak
end

function _cuda_memory_snapshot()
    info=CUDA.MemoryInfo(); io=IOBuffer(); CUDA.pool_status(io,info); current,peak=_process_memory()
    Dict("total_bytes"=>Int(info.total_bytes),"free_bytes"=>Int(info.free_bytes),"pool_reserved_bytes"=>Int(info.pool_reserved_bytes),
        "pool_used_bytes"=>Int(info.pool_used_bytes),"allocator_status_sha256"=>bytes2hex(sha256(take!(io))),
        "julia_working_set_bytes"=>current,"julia_peak_working_set_bytes"=>peak)
end

function _full_n6_memory_gate(estimated_bytes::Integer;external_used_bytes::Integer)
    gate=C.phase1_memory_gate(estimated_bytes;external_used_bytes)
    Dict("baseline_used_bytes"=>Int(gate["baseline_used_bytes"]),
        "baseline_used_gib"=>Float64(gate["baseline_used_gib"]),
        "estimated_bytes"=>Int(gate["estimated_bytes"]),
        "estimated_gib"=>Float64(gate["estimated_gib"]),
        "projected_total_used_bytes"=>Int(gate["projected_total_used_bytes"]),
        "projected_total_used_gib"=>Float64(gate["projected_total_used_gib"]),
        "limit_gib"=>7.2,"pass"=>gate["pass"])
end

function full_n6_complete_prefix(values::AbstractVector, limit::Integer)
    prefix=C.complete_prefix(values,limit;tol=1e-9)
    if prefix.cutoff_action=="excluded-straddling-cluster" && prefix.excluded_cutoff_cluster["last_state"]==length(values)
        error("oversolve tail does not close excluded cutoff cluster")
    end
    prefix
end

function solve_full_n6_blocklanczos(A::SparseMatrixCSC{Float64,Int64}, qhost::Matrix{Float64}, sector::AbstractDict; device::Bool)
    solve_states=sector["solve_states"]; krylovdim=sector["krylovdim"]
    size(A,1)==size(A,2)==size(qhost,1)==sector["dimension"] || error("full-N6 solver matrix/block dimension mismatch")
    size(qhost,2)==8 || error("full-N6 BlockLanczos block size must be eight")
    issymmetric(A) || error("full-N6 BlockLanczos requires exact CPU sparse symmetry")
    x0 = device ? (CUDA.allowscalar(false); KrylovKit.Block([CUDA.CuArray(Vector(view(qhost,:,j))) for j in axes(qhost,2)])) :
        KrylovKit.Block([Vector(view(qhost,:,j)) for j in axes(qhost,2)])
    operator = if device
        G=CUDA.CUSPARSE.CuSparseMatrixCSC(A); x->G*x
    else
        x->A*x
    end
    algorithm=KrylovKit.BlockLanczos(krylovdim=krylovdim,maxiter=100,tol=1e-8,qr_tol=1e-12,
        orth=KrylovKit.ModifiedGramSchmidt2(),eager=false,verbosity=0)
    started=time_ns(); values,vectors,info=KrylovKit.eigsolve(operator,x0,solve_states,:SR,algorithm); device && CUDA.synchronize()
    seconds=(time_ns()-started)/1e9
    vals=Float64.(real.(values)); X=hcat((Vector{Float64}(device ? Array(v) : v) for v in vectors)...)
    residual_vectors=hcat((Vector{Float64}(device ? Array(v) : v) for v in info.residual)...)
    normres=Float64.(collect(info.normres)); C.finite_eigensystem!(vals,X)
    length(vals)==size(residual_vectors,2)==length(normres) || error("full ConvergenceInfo count mismatch")
    all(isfinite,residual_vectors) && all(isfinite,normres) || error("full ConvergenceInfo contains nonfinite residuals")
    order=sortperm(vals); vals=vals[order]; X=X[:,order]; residual_vectors=residual_vectors[:,order]; normres=normres[order]
    length(vals)>=solve_states || error("BlockLanczos returned fewer than frozen solve_states")
    Int(info.converged)>=solve_states || error("BlockLanczos convergence count below frozen solve_states")
    length(normres)>=solve_states || error("BlockLanczos residual estimates incomplete")
    rawres=B._raw_residuals(A,vals,X); maximum(rawres)<=1e-6 || error("raw H residual exceeds 1e-6")
    rawgram=norm(X'*X-I,2); rawgram<=1e-10 || error("raw Gram operator norm exceeds 1e-10")
    convergence=_convergence_payload(Dict("converged"=>Int(info.converged),"numiter"=>Int(info.numiter),"numops"=>Int(info.numops),
        "normres"=>normres,"residual_vectors"=>residual_vectors),size(A,1),length(vals))
    report=Dict("actual_returned_states"=>length(vals),"convergence_info"=>_convergence_report(convergence),
        "raw_payload_sha256"=>_ev_payload_sha(vals,X,convergence),"raw_max_h_residual"=>maximum(rawres),"raw_h_residuals"=>rawres,
        "raw_gram_operator_norm"=>rawgram,"raw_gram_limit"=>1e-10,"eigensolve_seconds"=>seconds,
        "operator_symmetric_exact"=>true,"issymmetric_api_keyword_unsupported"=>true)
    (values=vals,vectors=X,convergence=convergence,report=report)
end

function prepare_full_n6_prefix(model, solved, sector::AbstractDict)
    prefix=full_n6_complete_prefix(solved.values,sector["comparison_state_limit"])
    vals=copy(solved.values[prefix.indices]); X=copy(solved.vectors[:,prefix.indices])
    levels,refinement=C.refine_eigensystem!(vals,X,model.hmat,model.l2mat,model.c2mat)
    cutoff=Dict("comparison_state_limit"=>prefix.comparison_state_limit,"published_state_count"=>prefix.validated_state_count,
        "cutoff_action"=>prefix.cutoff_action,"excluded_cutoff_cluster"=>prefix.excluded_cutoff_cluster,
        "energy_cluster_tolerance"=>prefix.energy_cluster_tolerance)
    (values=vals,vectors=X,levels=levels,refinement=refinement,cutoff=cutoff,published_prefix_payload_sha256=_ev_payload_sha(vals,X,nothing))
end

function _full_artifact_identity(sector, mode, repeat_index, init, solved, prepared, cuda_uuid; device::Bool)
    dev=device ? Dict("kind"=>"cuda","ordinal"=>Int(CUDA.deviceid(CUDA.device())),"name"=>string(CUDA.name(CUDA.device())),
        "runtime_version"=>string(CUDA.runtime_version()),"cuda_uuid"=>cuda_uuid) : Dict("kind"=>"cpu")
    device && pop!(dev,"kind")
    algorithm=Dict("algorithm"=>"BlockLanczos","which"=>":SR","symmetric_operator"=>true,
        "krylovdim"=>sector["krylovdim"],"maxiter"=>100,"tol"=>1e-8,"qr_tol"=>1e-12,
        "orthogonalizer"=>"ModifiedGramSchmidt2","eager"=>false,"verbosity"=>0,
        "symmetry_assertion_sha256"=>bytes2hex(sha256(codeunits("issymmetric(A)==true;explicit BlockLanczos;no issymmetric keyword"))))
    conv=solved.report["convergence_info"]
    convergence=Dict("converged"=>conv["converged"],"returned"=>solved.report["actual_returned_states"],
        "max_normres"=>maximum(conv["normres"]),"numiter"=>conv["numiter"],"numops"=>conv["numops"])
    Dict("backend_id"=>full_n6_backend_id,"namespace"=>full_n6_namespace,"contract_sha256"=>FULL_N6_CONTRACT_SHA256,
        "phase1_o5_contract_sha256"=>PHASE1_O5_CONTRACT_SHA256,"sector"=>sector["sector"],
        "algorithm"=>algorithm,"block_size"=>8,"block_rank"=>init["rank"],"mode"=>mode,"repeat_index"=>repeat_index,
        "seed"=>init["seed"],"seed_sha256"=>init["seed_sha256"],"seed_role"=>(mode=="analytic" ? "process_identity_only" : "cuda_sequential_random_seed"),
        "initialization_algorithm"=>(mode=="analytic" ? "analytic_formula_v2" : "CUDA.seed!;8 sequential CUDA.rand;host_qr_signfix"),
        "initial_raw_sha256"=>init["raw_payload_sha256"],"initial_post_qr_sha256"=>init["post_qr_payload_sha256"],
        "convergence"=>convergence,"requested_states"=>sector["solve_states"],"comparison_state_limit"=>sector["comparison_state_limit"],
        "published_state_count"=>prepared.cutoff["published_state_count"],"matrix_sha256"=>sector["hamiltonian_matrix_sha256"],
        "raw_payload_sha256"=>solved.report["raw_payload_sha256"],"oversolve_payload_sha256"=>_os_payload_sha(solved.values),
        "published_payload_sha256"=>prepared.published_prefix_payload_sha256,"device"=>dev,
        "cuda_toolchain_stdio"=>FULL_N6_CUDA_STDIO_MODE,"cache_io"=>"prohibited")
end

function _run_full_case(model,A,sector,mode::Symbol,repeat_index::Int,cuda_uuid::String)
    ordinal=findfirst(==(sector["sector"]),FULL_N6_SECTOR_ORDER); ordinal===nothing && error("unknown full-N6 sector ordinal")
    cpu_seed=0x6a000000+ordinal*100_000+repeat_index*1000+(mode===:analytic ? 1 : 2)
    gpu_seed=0x6b000000+ordinal*100_000+repeat_index*1000+(mode===:analytic ? 1 : 2)
    cblock,cinit=B.block_initialization(sector["dimension"],8,mode===:analytic ? :analytic : :cuda_random;seed=cpu_seed)
    gblock,ginit=B.block_initialization(sector["dimension"],8,mode===:analytic ? :analytic : :cuda_random;seed=gpu_seed)
    for init in (cinit,ginit); init["mode"]=string(mode); init["seed_role"]=(mode===:analytic ? "process_identity_only" : "cuda_sequential_random_seed") end
    cpu_solved=solve_full_n6_blocklanczos(A,cblock,sector;device=false)
    memory_before=_cuda_memory_snapshot()
    gpu_solved=solve_full_n6_blocklanczos(A,gblock,sector;device=true)
    memory_after=_cuda_memory_snapshot()
    cp=prepare_full_n6_prefix(model,cpu_solved,sector); gp=prepare_full_n6_prefix(model,gpu_solved,sector)
    cp.cutoff["cutoff_action"]==gp.cutoff["cutoff_action"] && cp.cutoff["published_state_count"]==gp.cutoff["published_state_count"] || error("CPU/GPU complete-prefix action/count mismatch")
    gpu_limit=max(10*cp.refinement["max_h_residual"],1e-8)
    gp.refinement["max_h_residual"]<=gpu_limit || error("GPU refined H residual exceeds applied limit")
    er=C.Phase0Common.eigenvalue_error(sort(cp.values),sort(gp.values)); er<=1e-8 || error("CPU/GPU unordered eigenvalue relative error exceeds 1e-8")
    projectors=C.labelled_projector_comparison(cp.levels,gp.levels;sine_tol=1e-6)
    row=Dict("block_size"=>8,"mode"=>string(mode),"status"=>"computed_unvalidated","cpu_initialization"=>cinit,"gpu_initialization"=>ginit,
        "cpu"=>merge(cpu_solved.report,Dict("refinement"=>cp.refinement,"cutoff"=>cp.cutoff,"published_prefix_payload_sha256"=>cp.published_prefix_payload_sha256,
            "oversolve_payload_sha256"=>_os_payload_sha(cpu_solved.values))),
        "gpu"=>merge(gpu_solved.report,Dict("refinement"=>gp.refinement,"cutoff"=>gp.cutoff,"published_prefix_payload_sha256"=>gp.published_prefix_payload_sha256,
            "oversolve_payload_sha256"=>_os_payload_sha(gpu_solved.values),"applied_gpu_residual_limit"=>gpu_limit,"actual_eigenvalue_relative_error"=>er)),
        "cpu_gpu_labelled_projector_comparison"=>projectors,
        "artifact_identity"=>Dict("cpu"=>_full_artifact_identity(sector,string(mode),repeat_index,cinit,cpu_solved,cp,cuda_uuid;device=false),
            "gpu"=>_full_artifact_identity(sector,string(mode),repeat_index,ginit,gpu_solved,gp,cuda_uuid;device=true)),
        "cache_policy"=>"no cache reads or writes; receipt-only fail-closed evidence",
        "_cpu_values"=>cp.values,"_cpu_vectors"=>cp.vectors,"_gpu_values"=>gp.values,"_gpu_vectors"=>gp.vectors,
        "_cpu_raw_values"=>cpu_solved.values,"_cpu_raw_vectors"=>cpu_solved.vectors,"_gpu_raw_values"=>gpu_solved.values,"_gpu_raw_vectors"=>gpu_solved.vectors,
        "_cpu_convergence"=>cpu_solved.convergence,"_gpu_convergence"=>gpu_solved.convergence,
        "_cpu_oversolve_values"=>cpu_solved.values,"_gpu_oversolve_values"=>gpu_solved.values)
    row,memory_before,memory_after
end

const _TRANSIENT_KEYS=("_cpu_values","_cpu_vectors","_gpu_values","_gpu_vectors","_cpu_raw_values","_cpu_raw_vectors","_gpu_raw_values","_gpu_raw_vectors","_cpu_convergence","_gpu_convergence","_cpu_oversolve_values","_gpu_oversolve_values")
_strip_transient!(row)=begin foreach(k->pop!(row,k,nothing),_TRANSIENT_KEYS); row end

function _process_identity(invocation_uuid::String,started_utc::String,cuda_uuid::String;ended_utc::String="pending")
    Dict("pid"=>Int(getpid()),"started_utc"=>started_utc,"ended_utc"=>ended_utc,"invocation_uuid"=>invocation_uuid,"cuda_uuid"=>cuda_uuid)
end

function _evidence_identity(kind,sector,mode,repeat_index,cuda_uuid,published)
    full_n6_binary_identity(;payload_kind=kind,role=startswith(kind,"cpu_") ? "cpu" : "gpu",sector,mode,
        repeat_index,cuda_uuid,published_state_count=published)
end

function _aggregate_provenance(source_manifest_sha256::String)
    head=get(ENV,"FULLN6_GIT_HEAD",""); branch=get(ENV,"FULLN6_GIT_BRANCH","")
    clean=get(ENV,"FULLN6_GIT_CLEAN","")
    occursin(r"^[0-9a-f]{40}$",head) || error("FULLN6_GIT_HEAD is missing or malformed")
    !isempty(branch) && strip(branch)==branch && !occursin(r"[\r\n\0]",branch) ||
        error("FULLN6_GIT_BRANCH is missing or malformed")
    clean=="1" || error("FULLN6_GIT_CLEAN must be the runner-validated value 1")
    Dict("source_manifest_sha256"=>source_manifest_sha256,"git_head"=>head,
        "git_branch"=>branch,"git_status"=>String[])
end

function _project_provenance(source_manifest_sha256::String)
    root=normpath(joinpath(@__DIR__,".."))
    merge(Dict("contract_sha256"=>require_full_n6_contract(),"phase1_o5_contract_sha256"=>PHASE1_O5_CONTRACT_SHA256,
        "project_sha256"=>C.sha256_file(joinpath(root,"Project.toml")),
        "manifest_sha256"=>C.sha256_file(joinpath(root,"Manifest.toml")),"local_preferences_sha256"=>C.sha256_file(joinpath(root,"LocalPreferences.toml")))
        ,_aggregate_provenance(source_manifest_sha256))
end

_string(x)=x isa AbstractString && !isempty(x)
_float(x)=typeof(x)===Float64 && isfinite(x)

function _utc_instant(value,label)
    value isa AbstractString || error("$label must be a UTC timestamp string")
    m=match(r"^([0-9]{4})-(0[1-9]|1[0-2])-([0-2][0-9]|3[01])T([01][0-9]|2[0-3]):([0-5][0-9]):([0-5][0-9])(?:\.([0-9]{1,9}))?Z$",value)
    m===nothing && error("$label is not a canonical UTC timestamp")
    fields=parse.(Int,m.captures[1:6])
    instant=try
        DateTime(fields...)
    catch
        error("$label is not a valid calendar timestamp")
    end
    fraction=m.captures[7]
    nanoseconds=fraction===nothing ? 0 : parse(Int,rpad(fraction,9,'0'))
    (instant,nanoseconds)
end

function _validate_process_identity!(p,label)
    _exact(p,("pid","started_utc","ended_utc","invocation_uuid","cuda_uuid"),label)
    _posint(p["pid"]) || error("$label pid malformed")
    all(_string(p[k]) for k in ("started_utc","ended_utc","invocation_uuid","cuda_uuid")) || error("$label string field malformed")
    started=_utc_instant(p["started_utc"],"$label started_utc")
    ended=_utc_instant(p["ended_utc"],"$label ended_utc")
    started<=ended || error("$label ends before it starts")
    _normal_invocation_uuid(p["invocation_uuid"]); _normal_uuid(p["cuda_uuid"]); p
end

function _validate_aggregate_provenance!(p,label)
    _exact(p,("source_manifest_sha256","git_head","git_branch","git_status"),label)
    _sha(p["source_manifest_sha256"]) && occursin(r"^[0-9a-f]{40}$",p["git_head"]) &&
        _string(p["git_branch"]) && p["git_status"] isa AbstractVector &&
        all(x->x isa AbstractString,p["git_status"]) && isempty(p["git_status"]) || error("$label malformed or dirty")
    p
end

function _validate_cutoff!(cutoff,sector,label)
    _exact(cutoff,("comparison_state_limit","published_state_count","cutoff_action","excluded_cutoff_cluster","energy_cluster_tolerance"),label)
    _expect(cutoff,"comparison_state_limit",sector["comparison_state_limit"],label); _expect(cutoff,"energy_cluster_tolerance",1e-9,label)
    _posint(cutoff["published_state_count"]) && cutoff["published_state_count"]<=sector["comparison_state_limit"] || error("$label count invalid")
    cutoff["cutoff_action"] in ("retained-closed-boundary","excluded-straddling-cluster") || error("$label action invalid")
    if cutoff["cutoff_action"]=="retained-closed-boundary"
        cutoff["published_state_count"]==sector["comparison_state_limit"] && cutoff["excluded_cutoff_cluster"]===nothing || error("$label retained boundary inconsistent")
    else
        ex=cutoff["excluded_cutoff_cluster"]; _exact(ex,("first_state","last_state","rank","energy_minimum","energy_maximum","reason"),"$label excluded cluster")
        all(_posint(ex[k]) for k in ("first_state","last_state","rank")) || error("$label excluded cluster integer malformed")
        ex["first_state"]==cutoff["published_state_count"]+1 && ex["first_state"]<=sector["comparison_state_limit"]<=ex["last_state"] || error("$label excluded cluster extent inconsistent")
        ex["rank"]==ex["last_state"]-ex["first_state"]+1 && ex["reason"]=="cutoff-straddling-energy-cluster" || error("$label excluded cluster rank/reason inconsistent")
        _float(ex["energy_minimum"]) && _float(ex["energy_maximum"]) && ex["energy_minimum"]<=ex["energy_maximum"] || error("$label excluded energies malformed")
    end
    cutoff
end

function _validate_refinement!(r,label)
    _exact(r,("energy_cluster_tolerance","l2_cluster_tolerance","clusters_resolved","minimum_cluster_singular","max_h_residual","max_l2_residual","max_c2_residual","gram_operator_norm"),label)
    _expect(r,"energy_cluster_tolerance",1e-9,label); _posint(r["clusters_resolved"]+1) || error("$label cluster count malformed")
    all(_float(r[k]) && r[k]>=0 for k in ("l2_cluster_tolerance","minimum_cluster_singular","max_h_residual","max_l2_residual","max_c2_residual","gram_operator_norm")) || error("$label metric malformed")
    maximum(r[k] for k in ("max_h_residual","max_l2_residual","max_c2_residual"))<=1e-6 || error("$label residual gate failed")
    r["gram_operator_norm"]<=1e-10 || error("$label Gram gate failed"); r
end

function _validate_projector!(p,label;limit=1e-6,expected_count::Integer)
    expected_count > 0 || error("$label expected state count must be positive")
    _exact(p,("energy_cluster_tolerance","label_tolerance","clusters","max_principal_sine"),label)
    _expect(p,"energy_cluster_tolerance",1e-9,label); _float(p["label_tolerance"]) && p["label_tolerance"]>0 || error("$label tolerance malformed")
    p["clusters"] isa AbstractVector && !isempty(p["clusters"]) || error("$label clusters missing")
    _float(p["max_principal_sine"]) && 0<=p["max_principal_sine"]<=limit || error("$label projector gate failed")
    total_rank=0; block_sines=Float64[]
    for cluster in p["clusters"]
        _exact(cluster,("energy_minimum","energy_diameter","rank","labelled_blocks"),"$label cluster")
        _float(cluster["energy_minimum"]) && _float(cluster["energy_diameter"]) && cluster["energy_diameter"]>=0 && _posint(cluster["rank"]) || error("$label cluster malformed")
        cluster["labelled_blocks"] isa AbstractVector && !isempty(cluster["labelled_blocks"]) || error("$label blocks missing")
        block_rank=0
        for block in cluster["labelled_blocks"]
            _exact(block,("ell","l2","c2","rank","principal_sine","union_rank"),"$label labelled block")
            _int(block["ell"]) && block["ell"]>=0 && _float(block["l2"]) && _float(block["c2"]) && _posint(block["rank"]) && _posint(block["union_rank"]) && _float(block["principal_sine"]) && 0<=block["principal_sine"]<=limit || error("$label block malformed or outside projector gate")
            block["union_rank"]==block["rank"] || error("$label labelled-block union rank mismatch")
            block_rank=Base.checked_add(block_rank,block["rank"]); push!(block_sines,Float64(block["principal_sine"]))
        end
        block_rank==cluster["rank"] || error("$label cluster rank is not the sum of labelled-block ranks")
        total_rank=Base.checked_add(total_rank,cluster["rank"])
    end
    total_rank==expected_count || error("$label total cluster rank does not equal the published state count")
    p["max_principal_sine"]==maximum(block_sines) || error("$label maximum principal sine is not derived from labelled blocks")
    p
end

function _validate_binary_summary!(e,kind,sector,mode,repeat_index,cuda_uuid,published)
    _exact(e,("path","file_sha256","byte_count","payload_sha256","dimension","count","format","format_version","identity_digest","identity","convergence_info"),"$kind evidence")
    _expect(e,"path",FULL_N6_EVIDENCE_LEAVES[kind],"$kind evidence"); _expect(e,"format_version",1,"$kind evidence")
    _expect(e,"format",endswith(kind,"oversolve") ? "O5N6OS1" : "O5N6EV1","$kind evidence")
    all(_sha(e[k]) for k in ("file_sha256","payload_sha256","identity_digest")) || error("$kind evidence hash malformed")
    _posint(e["byte_count"]) && e["byte_count"]<=FULL_N6_ALLOCATION_CEILING && _posint(e["dimension"]) && _posint(e["count"]) || error("$kind evidence count malformed")
    expected=_evidence_identity(kind,sector["sector"],mode,repeat_index,cuda_uuid,published)
    _validate_binary_identity!(e["identity"]); _strict_equal(e["identity"],expected) || error("$kind evidence identity mismatch")
    e["identity_digest"]==full_n6_identity_sha256(expected) || error("$kind evidence identity digest mismatch")
    e["dimension"]==sector["dimension"] || error("$kind evidence dimension mismatch")
    if endswith(kind,"published"); e["count"]==published || error("$kind published count mismatch")
    else; sector["solve_states"]<=e["count"]<=256 || error("$kind raw/oversolve count mismatch") end
    if endswith(kind,"_raw")
        ci=e["convergence_info"]; _exact(ci,("converged","numiter","numops","normres","residual_count","residual_payload_sha256"),"$kind convergence")
        all(_int(ci[k]) && ci[k]>=0 for k in ("converged","numiter","numops","residual_count")) || error("$kind convergence integer malformed")
        ci["converged"]>=sector["solve_states"] && ci["residual_count"]==e["count"] && ci["normres"] isa AbstractVector && length(ci["normres"])==e["count"] && all(_float(x) && x>=0 for x in ci["normres"]) && _sha(ci["residual_payload_sha256"]) || error("$kind convergence incomplete")
    else
        e["convergence_info"]===nothing || error("$kind must not carry ConvergenceInfo")
    end
    e
end

function _expected_full_n6_memory_estimate(sector)
    dim=sector["dimension"]; matrix_nnz=sector["matrix_nnz"]
    full_csc=2*matrix_nnz*(sizeof(Float64)+sizeof(Int64))+sizeof(Int64)*(dim+1)
    krylov=sizeof(Float64)*dim*(sector["krylovdim"]+2*sector["solve_states"]+32)
    workspace=256*2^20
    Dict("full_csc_bytes"=>full_csc,"krylov_and_state_bytes"=>krylov,
        "workspace_safety_bytes"=>workspace,
        "conservative_total_bytes"=>Base.checked_add(Base.checked_add(full_csc,krylov),workspace))
end

function _validate_memory_preflight!(memory,sector;successful::Bool)
    _exact(memory,("estimate","gate"),"full-N6 memory preflight")
    estimate=memory["estimate"]; _exact(estimate,("full_csc_bytes","krylov_and_state_bytes","workspace_safety_bytes","conservative_total_bytes"),"full-N6 memory estimate")
    all(_int(estimate[k]) && estimate[k]>=0 for k in keys(estimate)) || error("full-N6 memory estimate malformed")
    estimate["conservative_total_bytes"]==estimate["full_csc_bytes"]+estimate["krylov_and_state_bytes"]+estimate["workspace_safety_bytes"] || error("full-N6 memory estimate sum mismatch")
    _strict_equal(estimate,_expected_full_n6_memory_estimate(sector)) || error("full-N6 memory estimate does not match the frozen sector dimensions and solver sizes")
    gate=memory["gate"]; _exact(gate,("baseline_used_bytes","baseline_used_gib","estimated_bytes","estimated_gib","projected_total_used_bytes","projected_total_used_gib","limit_gib","pass"),"full-N6 memory gate")
    all(_int(gate[k]) && gate[k]>=0 for k in ("baseline_used_bytes","estimated_bytes","projected_total_used_bytes")) &&
        all(_float(gate[k]) && gate[k]>=0 for k in ("baseline_used_gib","estimated_gib","projected_total_used_gib","limit_gib")) &&
        gate["limit_gib"]==7.2 && gate["pass"] isa Bool || error("full-N6 memory gate malformed")
    gate["estimated_bytes"]==estimate["conservative_total_bytes"] && gate["projected_total_used_bytes"]==gate["baseline_used_bytes"]+gate["estimated_bytes"] || error("full-N6 memory gate arithmetic mismatch")
    gib=Float64(2^30)
    gate["baseline_used_gib"]==gate["baseline_used_bytes"]/gib &&
        gate["estimated_gib"]==gate["estimated_bytes"]/gib &&
        gate["projected_total_used_gib"]==gate["projected_total_used_bytes"]/gib ||
        error("full-N6 memory gate byte/GiB fields disagree")
    recomputed_pass=gate["projected_total_used_bytes"]<=floor(Int,gate["limit_gib"]*gib)
    gate["pass"]===recomputed_pass || error("full-N6 memory gate pass flag disagrees with the numerical limit")
    successful && !recomputed_pass && error("successful full-N6 child exceeds the 7.2 GiB memory limit")
    memory
end

function _validate_artifact_identity!(artifact,side,c,sector,row,init,solve)
    _exact(artifact,("backend_id","namespace","contract_sha256","phase1_o5_contract_sha256","sector","algorithm",
        "block_size","block_rank","mode","repeat_index","seed","seed_sha256","seed_role","initialization_algorithm",
        "initial_raw_sha256","initial_post_qr_sha256","convergence","requested_states","comparison_state_limit",
        "published_state_count","matrix_sha256","raw_payload_sha256","oversolve_payload_sha256",
        "published_payload_sha256","device","cuda_toolchain_stdio","cache_io"),"full-N6 $side artifact identity")
    for (key,value) in (("backend_id",full_n6_backend_id),("namespace",full_n6_namespace),
            ("contract_sha256",FULL_N6_CONTRACT_SHA256),("phase1_o5_contract_sha256",PHASE1_O5_CONTRACT_SHA256),
            ("sector",c["sector"]),("block_size",8),("block_rank",8),("mode",c["mode"]),
            ("repeat_index",c["repeat_index"]),("requested_states",sector["solve_states"]),
            ("comparison_state_limit",sector["comparison_state_limit"]),("matrix_sha256",sector["hamiltonian_matrix_sha256"]),
            ("cuda_toolchain_stdio",FULL_N6_CUDA_STDIO_MODE),("cache_io","prohibited")); _expect(artifact,key,value,"full-N6 $side artifact identity") end
    for (key,source) in (("seed","seed"),("seed_sha256","seed_sha256"),("seed_role","seed_role"),
            ("initial_raw_sha256","raw_payload_sha256"),("initial_post_qr_sha256","post_qr_payload_sha256"))
        _expect(artifact,key,init[source],"full-N6 $side artifact identity")
    end
    expected_initialization=c["mode"]=="analytic" ? "analytic_formula_v2" : "CUDA.seed!;8 sequential CUDA.rand;host_qr_signfix"
    _expect(artifact,"initialization_algorithm",expected_initialization,"full-N6 $side artifact identity")
    for (key,value) in (("published_state_count",solve["cutoff"]["published_state_count"]),
            ("published_payload_sha256",solve["published_prefix_payload_sha256"]),("raw_payload_sha256",solve["raw_payload_sha256"]),
            ("oversolve_payload_sha256",solve["oversolve_payload_sha256"])); _expect(artifact,key,value,"full-N6 $side artifact identity") end
    algorithm=artifact["algorithm"]; _exact(algorithm,("algorithm","which","symmetric_operator","krylovdim","maxiter","tol","qr_tol","orthogonalizer","eager","verbosity","symmetry_assertion_sha256"),"full-N6 $side algorithm")
    for (key,value) in (("algorithm","BlockLanczos"),("which",":SR"),("symmetric_operator",true),
            ("krylovdim",sector["krylovdim"]),("maxiter",100),("tol",1e-8),("qr_tol",1e-12),
            ("orthogonalizer","ModifiedGramSchmidt2"),("eager",false),("verbosity",0)); _expect(algorithm,key,value,"full-N6 $side algorithm") end
    _sha(algorithm["symmetry_assertion_sha256"]) || error("full-N6 $side symmetry assertion hash malformed")
    convergence=artifact["convergence"]; _exact(convergence,("converged","returned","max_normres","numiter","numops"),"full-N6 $side artifact convergence")
    report=solve["convergence_info"]
    for (key,value) in (("converged",report["converged"]),("returned",solve["actual_returned_states"]),
            ("max_normres",maximum(report["normres"])),("numiter",report["numiter"]),("numops",report["numops"])); _expect(convergence,key,value,"full-N6 $side artifact convergence") end
    device=artifact["device"]
    if side=="cpu"
        _exact(device,("kind",),"full-N6 CPU device"); _expect(device,"kind","cpu","full-N6 CPU device")
    else
        _exact(device,("ordinal","name","runtime_version","cuda_uuid"),"full-N6 GPU device")
        device["ordinal"]==0 && device["name"]=="NVIDIA GeForce RTX 4070" && _string(device["runtime_version"]) &&
            device["cuda_uuid"]==c["repeat_identity"]["cuda_uuid"] || error("full-N6 GPU device identity mismatch")
    end
    artifact
end

function validate_full_n6_child!(c::AbstractDict)
    _exact(c,("schema_version","status","batch","sector","mode","repeat_index","backend_id","namespace","environment","input_identity","memory_preflight","row","repeat_identity","published_evidence","failures"),"full-N6 child")
    tag=c["sector"]; tag in FULL_N6_SECTOR_ORDER || error("full-N6 child sector invalid"); mode=c["mode"]
    mode in FULL_N6_MODES && _int(c["repeat_index"]) && c["repeat_index"] in 1:3 || error("full-N6 child repeat invalid")
    for (k,v) in (("schema_version","phase1b-full-n6-repeat-child-v1"),("batch","N6_$(tag)_full_n6_repeat"),("backend_id",full_n6_backend_id),("namespace",full_n6_namespace)); _expect(c,k,v,"full-N6 child") end
    c["status"] in ("computed_unvalidated","failed") && c["failures"] isa AbstractVector && all(_string,c["failures"]) || error("full-N6 child status/failures malformed")
    r=c["repeat_identity"]; _exact(r,("sector","mode","repeat_index","backend_id","namespace","contract_sha256","phase1_o5_contract_sha256","pid","started_utc","ended_utc","invocation_uuid","cuda_uuid"),"full-N6 repeat identity")
    for k in ("sector","mode","repeat_index","backend_id","namespace"); _expect(r,k,c[k],"full-N6 repeat identity") end
    _sha(r["contract_sha256"]) || error("full-N6 repeat contract SHA malformed")
    _expect(r,"phase1_o5_contract_sha256",PHASE1_O5_CONTRACT_SHA256,"full-N6 repeat identity")
    _validate_process_identity!(Dict(k=>r[k] for k in ("pid","started_utc","ended_utc","invocation_uuid","cuda_uuid")),"full-N6 repeat process")
    if c["status"]=="failed"
        !isempty(c["failures"]) || error("failed full-N6 child lacks failure")
        all(c[k] isa AbstractDict && isempty(c[k]) for k in ("environment","input_identity","memory_preflight","published_evidence")) || error("failed full-N6 child diagnostic containers must be empty")
        c["row"]===nothing || error("failed full-N6 child row must be null")
        return c
    end
    _expect(r,"contract_sha256",FULL_N6_CONTRACT_SHA256,"full-N6 repeat identity")
    isempty(c["failures"]) || error("successful full-N6 child has failures"); sector=full_n6_sector_contract(tag); _assert_sector_identity!(c["input_identity"],tag)
    _validate_memory_preflight!(c["memory_preflight"],sector;successful=true)
    c["memory_preflight"]["gate"]["pass"]===true || error("successful full-N6 child memory preflight gate failed")
    env=c["environment"]; _exact(env,("cuda_functional","scalar_indexing_disabled","cuda_uuid","cuda_toolchain_stdio","process_identity","source_manifest","versions","project_provenance","in_process_memory"),"full-N6 environment")
    env["cuda_functional"]===true && env["scalar_indexing_disabled"]===true && env["cuda_uuid"]==r["cuda_uuid"] || error("full-N6 CUDA environment mismatch")
    _expect(env,"cuda_toolchain_stdio",FULL_N6_CUDA_STDIO_MODE,"full-N6 environment")
    _validate_process_identity!(env["process_identity"],"full-N6 environment process"); _strict_equal(env["process_identity"],Dict(k=>r[k] for k in ("pid","started_utc","ended_utc","invocation_uuid","cuda_uuid"))) || error("full-N6 process bindings differ")
    _validate_source_manifest_object!(env["source_manifest"])
    _exact(env["versions"],("julia","FuzzifiED","CUDA","KrylovKit"),"full-N6 versions")
    _strict_equal(env["versions"],Dict("julia"=>"1.10.12","FuzzifiED"=>"1.3.0","CUDA"=>"5.11.3","KrylovKit"=>"0.10.4")) || error("full-N6 runtime versions mismatch")
    _exact(env["project_provenance"],("contract_sha256","phase1_o5_contract_sha256","source_manifest_sha256","git_head","git_branch","git_status","project_sha256","manifest_sha256","local_preferences_sha256"),"full-N6 provenance")
    p=env["project_provenance"]
    p["contract_sha256"]==FULL_N6_CONTRACT_SHA256 && p["phase1_o5_contract_sha256"]==PHASE1_O5_CONTRACT_SHA256 &&
        all(_sha(p[k]) for k in ("source_manifest_sha256","project_sha256","manifest_sha256","local_preferences_sha256")) &&
        p["project_sha256"]==FULL_N6_IMMUTABLE_HASHES["Project.toml"] &&
        p["manifest_sha256"]==FULL_N6_IMMUTABLE_HASHES["Manifest.toml"] &&
        p["local_preferences_sha256"]==FULL_N6_IMMUTABLE_HASHES["LocalPreferences.toml"] &&
        occursin(r"^[0-9a-f]{40}$",p["git_head"]) && _string(p["git_branch"]) &&
        p["git_status"] isa AbstractVector && isempty(p["git_status"]) || error("full-N6 provenance malformed, mutable, or dirty")
    memory=env["in_process_memory"]; _exact(memory,("before","after","pinned_host_allocation_bytes"),"full-N6 in-process memory"); _expect(memory,"pinned_host_allocation_bytes",0,"full-N6 in-process memory")
    for side in ("before","after")
        snap=memory[side]; _exact(snap,("total_bytes","free_bytes","pool_reserved_bytes","pool_used_bytes","allocator_status_sha256","julia_working_set_bytes","julia_peak_working_set_bytes"),"full-N6 memory $side")
        all(k->_int(snap[k]) && snap[k]>=0,("total_bytes","free_bytes","pool_reserved_bytes","pool_used_bytes","julia_working_set_bytes","julia_peak_working_set_bytes")) && snap["total_bytes"]>0 && _sha(snap["allocator_status_sha256"]) || error("full-N6 memory $side malformed")
    end
    row=c["row"]; _exact(row,("block_size","mode","status","cpu_initialization","gpu_initialization","cpu","gpu","cpu_gpu_labelled_projector_comparison","artifact_identity","cache_policy"),"full-N6 row")
    for (k,v) in (("block_size",8),("mode",mode),("status","computed_unvalidated"),("cache_policy","no cache reads or writes; receipt-only fail-closed evidence")); _expect(row,k,v,"full-N6 row") end
    for initname in ("cpu_initialization","gpu_initialization")
        init=row[initname]; _exact(init,("mode","seed","seed_sha256","seed_role","raw_payload_sha256","post_qr_payload_sha256","rank","minimum_singular","rank_tolerance","post_qr_gram_operator_norm"),"full-N6 initialization")
        init["mode"]==mode && _string(init["seed"]) && init["rank"]==8 &&
            all(_sha(init[k]) for k in ("seed_sha256","raw_payload_sha256","post_qr_payload_sha256")) &&
            init["seed_role"]==(mode=="analytic" ? "process_identity_only" : "cuda_sequential_random_seed") &&
            all(_float(init[k]) && init[k]>=0 for k in ("minimum_singular","rank_tolerance","post_qr_gram_operator_norm")) &&
            init["minimum_singular"]>0 && init["rank_tolerance"]>0 && init["post_qr_gram_operator_norm"]<=1e-12 ||
            error("full-N6 initialization malformed")
    end
    for side in ("cpu","gpu")
        solve=row[side]; base=("actual_returned_states","convergence_info","cutoff","eigensolve_seconds","operator_symmetric_exact","issymmetric_api_keyword_unsupported","published_prefix_payload_sha256","raw_payload_sha256","oversolve_payload_sha256","raw_h_residuals","raw_max_h_residual","raw_gram_operator_norm","raw_gram_limit","refinement")
        keys=side=="gpu" ? (base...,"actual_eigenvalue_relative_error","applied_gpu_residual_limit") : base; _exact(solve,keys,"full-N6 $side solve")
        _posint(solve["actual_returned_states"]) && solve["actual_returned_states"]>=sector["solve_states"] &&
            solve["raw_h_residuals"] isa AbstractVector && length(solve["raw_h_residuals"])==solve["actual_returned_states"] &&
            all(_float(x) && x>=0 for x in solve["raw_h_residuals"]) && _float(solve["raw_max_h_residual"]) &&
            solve["raw_max_h_residual"]==maximum(solve["raw_h_residuals"]) && solve["raw_max_h_residual"]<=1e-6 &&
            _float(solve["raw_gram_operator_norm"]) && 0<=solve["raw_gram_operator_norm"]<=1e-10 &&
            solve["raw_gram_limit"]==1e-10 && _float(solve["eigensolve_seconds"]) && solve["eigensolve_seconds"]>=0 &&
            solve["operator_symmetric_exact"]===true && solve["issymmetric_api_keyword_unsupported"]===true &&
            all(_sha(solve[k]) for k in ("published_prefix_payload_sha256","raw_payload_sha256","oversolve_payload_sha256")) ||
            error("full-N6 $side raw gate failed")
        _validate_cutoff!(solve["cutoff"],sector,"full-N6 $side cutoff"); _validate_refinement!(solve["refinement"],"full-N6 $side refinement")
        ci=solve["convergence_info"]; _exact(ci,("converged","normres","numiter","numops"),"full-N6 $side ConvergenceInfo")
        _int(ci["converged"]) && ci["converged"]>=sector["solve_states"] && _int(ci["numiter"]) && ci["numiter"]>=0 &&
            _int(ci["numops"]) && ci["numops"]>=0 && length(ci["normres"])==solve["actual_returned_states"] &&
            all(_float(x) && x>=0 for x in ci["normres"]) || error("full-N6 $side ConvergenceInfo incomplete")
    end
    row["cpu"]["cutoff"]["cutoff_action"]==row["gpu"]["cutoff"]["cutoff_action"] && row["cpu"]["cutoff"]["published_state_count"]==row["gpu"]["cutoff"]["published_state_count"] || error("full-N6 CPU/GPU cutoff action/count differs")
    row["gpu"]["actual_eigenvalue_relative_error"]<=1e-8 || error("full-N6 direct eigenvalue gate failed")
    published=row["cpu"]["cutoff"]["published_state_count"]
    _validate_projector!(row["cpu_gpu_labelled_projector_comparison"],"full-N6 direct projector";limit=1e-6,expected_count=published)
    ev=c["published_evidence"]; _exact(ev,FULL_N6_PAYLOAD_KINDS,"full-N6 evidence set")
    for kind in FULL_N6_PAYLOAD_KINDS; _validate_binary_summary!(ev[kind],kind,sector,mode,c["repeat_index"],r["cuda_uuid"],published) end
    ev["cpu_raw"]["count"]==ev["cpu_oversolve"]["count"] && ev["gpu_raw"]["count"]==ev["gpu_oversolve"]["count"] || error("full-N6 raw/oversolve count mismatch")
    artifacts=row["artifact_identity"]; _exact(artifacts,("cpu","gpu"),"full-N6 artifact identities")
    _validate_artifact_identity!(artifacts["cpu"],"cpu",c,sector,row,row["cpu_initialization"],row["cpu"])
    _validate_artifact_identity!(artifacts["gpu"],"gpu",c,sector,row,row["gpu_initialization"],row["gpu"])
    for (kind,side,field) in (("cpu_published","cpu","published_payload_sha256"),
            ("gpu_published","gpu","published_payload_sha256"),("cpu_raw","cpu","raw_payload_sha256"),
            ("gpu_raw","gpu","raw_payload_sha256"),("cpu_oversolve","cpu","oversolve_payload_sha256"),
            ("gpu_oversolve","gpu","oversolve_payload_sha256"))
        ev[kind]["payload_sha256"]==artifacts[side][field] || error("full-N6 artifact/evidence payload mismatch: $kind")
    end
    c
end

function validate_full_n6_child_receipt!(d::AbstractDict;expected_contract_sha256::String=FULL_N6_CONTRACT_SHA256)
    _exact(d,("schema_version","status","sector","mode","repeat_index","invocation_uuid","exit_code","component_relative_path","component_sha256","component_schema","component_status","evidence_sha256","telemetry_relative_path","telemetry_sha256","telemetry","contract_sha256","phase1_o5_contract_sha256","original_workspace_path","effective_launch_workspace_path","stdout_sha256","stderr_sha256","process_identity"),"full-N6 child receipt")
    for (k,v) in (("schema_version","phase1b-full-n6-repeat-child-receipt-v1"),("component_relative_path","phase1b_full_n6_repeat_child.json"),("telemetry_relative_path","external_gpu_telemetry.json"),("contract_sha256",expected_contract_sha256),("phase1_o5_contract_sha256",PHASE1_O5_CONTRACT_SHA256)); _expect(d,k,v,"full-N6 child receipt") end
    d["sector"] in FULL_N6_SECTOR_ORDER && d["mode"] in FULL_N6_MODES && _int(d["repeat_index"]) && d["repeat_index"] in 1:3 && _int(d["exit_code"]) || error("full-N6 child receipt identity malformed")
    _validate_process_identity!(d["process_identity"],"full-N6 receipt process"); d["invocation_uuid"]==d["process_identity"]["invocation_uuid"] || error("full-N6 receipt invocation binding mismatch")
    all(_string(d[k]) for k in ("original_workspace_path","effective_launch_workspace_path")) || error("full-N6 receipt workspace path malformed")
    all(_sha(d[k]) for k in ("telemetry_sha256","stdout_sha256","stderr_sha256")) || error("full-N6 receipt log hash malformed")
    d["status"] in ("computed_unvalidated","failed") && d["component_schema"] isa AbstractString &&
        d["component_status"] in ("computed_unvalidated","failed","missing","unreadable") &&
        d["component_sha256"] isa AbstractString && d["evidence_sha256"] isa AbstractDict || error("full-N6 receipt status malformed")
    t=d["telemetry"]
    _exact(t,("schema_version","prelaunch_baseline","baseline","samples","sample_count","target_pid_sample_count","peak_total_used_mib","limit_mib","pass"),"full-N6 telemetry")
    _expect(t,"schema_version","phase1b-full-n6-external-gpu-telemetry-v1","full-N6 telemetry")
    _expect(t,"limit_mib",7372.8,"full-N6 telemetry")
    t["samples"] isa AbstractVector && _int(t["sample_count"]) && t["sample_count"]==length(t["samples"]) &&
        _int(t["target_pid_sample_count"]) && t["target_pid_sample_count"]>=0 &&
        _float(t["peak_total_used_mib"]) && t["peak_total_used_mib"]>=0 && t["pass"] isa Bool || error("full-N6 telemetry summary malformed")
    for (label,sample) in (("prelaunch baseline",t["prelaunch_baseline"]),("child baseline",t["baseline"]))
        _validate_telemetry_sample!(sample,"full-N6 $label")
    end
    for sample in t["samples"]; _validate_telemetry_sample!(sample,"full-N6 telemetry sample") end
    pre=t["prelaunch_baseline"]; baseline=t["baseline"]
    pre["pid"]==0 && pre["target_pid_present"]===false || error("full-N6 prelaunch telemetry identity malformed")
    all(s->s["used_mib"]<=s["total_mib"],Any[pre,baseline,t["samples"]...]) || error("full-N6 telemetry used memory exceeds device total")
    recomputed_peak=maximum(s["used_mib"] for s in Any[pre,baseline,t["samples"]...])
    t["peak_total_used_mib"]==recomputed_peak || error("full-N6 telemetry peak is not derived from samples")
    recomputed_target_count=count(s->s["target_pid_present"]===true,t["samples"])
    t["target_pid_sample_count"]==recomputed_target_count || error("full-N6 telemetry target-PID count mismatch")
    same_process=baseline["pid"]==d["process_identity"]["pid"] && baseline["device_uuid"]==d["process_identity"]["cuda_uuid"] &&
        pre["device_uuid"]==baseline["device_uuid"] && pre["device_name"]==baseline["device_name"] &&
        all(s->s["pid"]==d["process_identity"]["pid"] && s["device_uuid"]==d["process_identity"]["cuda_uuid"],t["samples"])
    recomputed_pass=t["sample_count"]>=2 && recomputed_target_count>=1 && same_process && recomputed_peak<=t["limit_mib"]
    t["pass"]===recomputed_pass || error("full-N6 telemetry pass flag disagrees with samples")
    if d["status"]=="computed_unvalidated"
        d["exit_code"]==0 && d["component_schema"]=="phase1b-full-n6-repeat-child-v1" && d["component_status"]=="computed_unvalidated" && _sha(d["component_sha256"]) || error("successful full-N6 receipt component invalid")
        _exact(d["evidence_sha256"],FULL_N6_PAYLOAD_KINDS,"full-N6 receipt evidence hashes"); all(_sha,values(d["evidence_sha256"])) || error("full-N6 receipt evidence hash malformed")
        t["pass"]===true && t["sample_count"]>=2 && t["target_pid_sample_count"]>=1 && t["peak_total_used_mib"]<=7372.8 || error("full-N6 telemetry gate failed")
        same_process || error("full-N6 telemetry process binding mismatch")
    elseif d["component_status"]=="missing"
        isempty(d["component_sha256"]) && d["component_schema"]=="missing" && isempty(d["evidence_sha256"]) || error("missing full-N6 child receipt is inconsistent")
    elseif d["component_status"]=="unreadable"
        _sha(d["component_sha256"]) && d["component_schema"]=="unreadable" && isempty(d["evidence_sha256"]) || error("unreadable full-N6 child receipt is inconsistent")
    else
        _sha(d["component_sha256"]) && d["component_schema"]=="phase1b-full-n6-repeat-child-v1" || error("readable failed full-N6 child receipt is inconsistent")
        if d["component_status"]=="computed_unvalidated"
            d["exit_code"]!=0 || t["pass"]===false || error("failed wrapper full-N6 receipt lacks a wrapper failure")
            _exact(d["evidence_sha256"],FULL_N6_PAYLOAD_KINDS,"failed wrapper full-N6 evidence hashes")
            all(_sha,values(d["evidence_sha256"])) || error("failed wrapper full-N6 evidence hash malformed")
        else
            isempty(d["evidence_sha256"]) || error("failed full-N6 component unexpectedly claims evidence")
        end
    end
    d
end

function _validate_telemetry_sample!(sample,label)
    _exact(sample,("timestamp_utc","device_uuid","device_name","pid","target_pid_present","total_mib","used_mib","utilization_percent"),label)
    _utc_instant(sample["timestamp_utc"],"$label timestamp_utc")
    _normal_uuid(sample["device_uuid"])==sample["device_uuid"] &&
        sample["device_name"]=="NVIDIA GeForce RTX 4070" && _int(sample["pid"]) && sample["pid"]>=0 &&
        sample["target_pid_present"] isa Bool && _float(sample["total_mib"]) && sample["total_mib"]>0 &&
        _float(sample["used_mib"]) && sample["used_mib"]>=0 && _float(sample["utilization_percent"]) &&
        0<=sample["utilization_percent"]<=100 || error("$label malformed")
    sample
end

_child_key(x)=(x["sector"],x["mode"],x["repeat_index"])
_pair_order(x)=(findfirst(==(x["sector"]),FULL_N6_SECTOR_ORDER),findfirst(==(x["mode"]),FULL_N6_MODES),x["repeat_index"])

function validate_full_n6_exact_children!(entries;sector::Union{Nothing,String}=nothing)
    entries isa AbstractVector || error("full-N6 children must be an array")
    sectors=sector===nothing ? FULL_N6_SECTOR_ORDER : (sector,)
    expected=Set((s,m,r) for s in sectors for m in FULL_N6_MODES for r in 1:3)
    observed=Set{Tuple{String,String,Int}}()
    for entry in entries
        entry isa AbstractDict || error("full-N6 child entry malformed")
        s=get(entry,"sector",nothing); m=get(entry,"mode",nothing); r=get(entry,"repeat_index",nothing)
        s isa String && m isa String && _int(r) || error("full-N6 child identity type mismatch")
        push!(observed,(s,m,r))
    end
    length(entries)==length(expected) && length(observed)==length(entries) && observed==expected || error("full-N6 child set is not exact")
    length(entries)
end

function validate_full_n6_comparisons!(comparisons,children;sector::Union{Nothing,String}=nothing)
    comparisons isa AbstractVector || error("full-N6 comparisons must be an array")
    lookup=Dict(_child_key(c)=>c for c in children)
    sectors=sector===nothing ? FULL_N6_SECTOR_ORDER : (sector,)
    expected=Set{Tuple{Tuple{String,String,Int},Tuple{String,String,Int}}}()
    for s in sectors
        ids=[(s,m,r) for m in FULL_N6_MODES for r in 1:3]
        for j in 2:6, i in 1:j-1; push!(expected,(ids[i],ids[j])) end
    end
    observed=Set{Tuple{Tuple{String,String,Int},Tuple{String,String,Int}}}()
    for cmp in comparisons
        _exact(cmp,("sector","kind","left","right","eigenvalue_spread","labelled_projector"),"full-N6 repeat comparison")
        left,right=cmp["left"],cmp["right"]
        for (side,x) in (("left",left),("right",right)); _exact(x,("sector","mode","repeat_index","invocation_uuid"),"comparison $side identity") end
        lk=(left["sector"],left["mode"],left["repeat_index"]); rk=(right["sector"],right["mode"],right["repeat_index"])
        lk!=rk && lk[1]==rk[1]==cmp["sector"] || error("self or cross-sector comparison prohibited")
        haskey(lookup,lk) && haskey(lookup,rk) && lookup[lk]["process_identity"]["invocation_uuid"]==left["invocation_uuid"] && lookup[rk]["process_identity"]["invocation_uuid"]==right["invocation_uuid"] || error("comparison child binding mismatch")
        _pair_order(left)<_pair_order(right) || error("comparison pair is not canonical")
        cmp["kind"]==(lk[2]==rk[2] ? "within_mode" : "cross_mode") || error("comparison kind mismatch")
        _float(cmp["eigenvalue_spread"]) && cmp["eigenvalue_spread"]<=1e-10 || error("comparison eigenvalue gate failed")
        left_count=lookup[lk]["complete_prefix_replay"]["agreed_published_state_count"]
        right_count=lookup[rk]["complete_prefix_replay"]["agreed_published_state_count"]
        _posint(left_count) && left_count==right_count || error("comparison children disagree on published state count")
        _validate_projector!(cmp["labelled_projector"],"full-N6 pair projector";limit=1e-7,expected_count=left_count)
        push!(observed,(lk,rk))
    end
    length(comparisons)==length(expected) && length(observed)==length(comparisons) && observed==expected || error("full-N6 comparison set is not exact")
    length(comparisons)
end

function _validate_replay_binary!(e,kind,sector,published)
    _exact(e,("payload_kind","file_sha256","payload_sha256","identity_digest","byte_count","count","dimension"),"full-N6 aggregate $kind binary")
    _expect(e,"payload_kind",kind,"full-N6 aggregate $kind binary")
    all(_sha(e[k]) for k in ("file_sha256","payload_sha256","identity_digest")) || error("full-N6 aggregate $kind hash malformed")
    _posint(e["byte_count"]) && e["byte_count"]<=FULL_N6_ALLOCATION_CEILING && _posint(e["count"]) &&
        e["dimension"]==sector["dimension"] || error("full-N6 aggregate $kind size malformed")
    if endswith(kind,"published")
        e["count"]==published || error("full-N6 aggregate $kind published count mismatch")
    else
        sector["solve_states"]<=e["count"]<=256 || error("full-N6 aggregate $kind solve count mismatch")
    end
    e
end

function _validate_raw_replay_side!(side,sector,label)
    _exact(side,("count","file_sha256","payload_sha256","identity_digest","max_h_residual","gram_operator_norm"),label)
    _posint(side["count"]) && all(_sha(side[k]) for k in ("file_sha256","payload_sha256","identity_digest")) || error("$label identity malformed")
    sector["solve_states"]<=side["count"]<=256 && _float(side["max_h_residual"]) && 0<=side["max_h_residual"]<=1e-6 &&
        _float(side["gram_operator_norm"]) && 0<=side["gram_operator_norm"]<=1e-10 || error("$label numerical gate failed")
    side
end

function _validate_cutoff_replay_side!(side,sector,label)
    _exact(side,("cutoff_action","published_state_count","excluded_cutoff_cluster"),label)
    expanded=Dict("comparison_state_limit"=>sector["comparison_state_limit"],"published_state_count"=>side["published_state_count"],
        "cutoff_action"=>side["cutoff_action"],"excluded_cutoff_cluster"=>side["excluded_cutoff_cluster"],"energy_cluster_tolerance"=>1e-9)
    _validate_cutoff!(expanded,sector,label); side
end

function _validate_child_binding!(b,child)
    _exact(b,("sector","mode","repeat_index","invocation_uuid","directory_relative_path","component_relative_path","component_sha256","receipt_relative_path","receipt_sha256","process_identity","evidence_sha256","source_manifest_sha256","git_head","git_branch","git_status"),"full-N6 aggregate child binding")
    for key in ("sector","mode","repeat_index"); _expect(b,key,child[key],"full-N6 aggregate child binding") end
    _expect(b,"invocation_uuid",child["process_identity"]["invocation_uuid"],"full-N6 aggregate child binding")
    child_leaf="$(child["mode"])-$(child["repeat_index"])"
    for (key,value) in (("directory_relative_path",_relative_slash(child["sector"],child_leaf)),
            ("component_relative_path",_relative_slash(child["sector"],child_leaf,"phase1b_full_n6_repeat_child.json")),
            ("receipt_relative_path",_relative_slash(child["sector"],child_leaf,"child_receipt.json")))
        _expect(b,key,value,"full-N6 aggregate child path")
    end
    all(_sha(b[k]) for k in ("component_sha256","receipt_sha256","source_manifest_sha256")) || error("full-N6 child binding hash malformed")
    occursin(r"^[0-9a-f]{40}$",b["git_head"]) && _string(b["git_branch"]) && b["git_status"] isa AbstractVector && isempty(b["git_status"]) || error("full-N6 child binding Git provenance malformed or dirty")
    _validate_process_identity!(b["process_identity"],"full-N6 aggregate binding process")
    _strict_equal(b["process_identity"],child["process_identity"]) || error("full-N6 aggregate binding process mismatch")
    _exact(b["evidence_sha256"],FULL_N6_PAYLOAD_KINDS,"full-N6 aggregate binding evidence hashes")
    all(_sha,values(b["evidence_sha256"])) || error("full-N6 aggregate binding evidence hash malformed")
    b
end

function _validate_aggregate_child!(c,sector)
    _exact(c,("sector","mode","repeat_index","process_identity","child_binding","cpu_binary","gpu_binary","cpu_oversolve","gpu_oversolve","raw_replay","complete_prefix_replay","cpu_refinement","gpu_refinement","direct_eigenvalue_relative_error","direct_projector"),"full-N6 aggregate child")
    c["sector"]==sector["sector"] && c["mode"] in FULL_N6_MODES && _int(c["repeat_index"]) && c["repeat_index"] in 1:3 || error("full-N6 aggregate child identity malformed")
    _validate_process_identity!(c["process_identity"],"full-N6 aggregate child process")
    _validate_child_binding!(c["child_binding"],c)
    published=c["complete_prefix_replay"]["agreed_published_state_count"]
    for (key,kind) in (("cpu_binary","cpu_published"),("gpu_binary","gpu_published"),("cpu_oversolve","cpu_oversolve"),("gpu_oversolve","gpu_oversolve"))
        _validate_replay_binary!(c[key],kind,sector,published)
    end
    raw=c["raw_replay"]; _exact(raw,("cpu","gpu"),"full-N6 aggregate raw replay")
    c["child_binding"]["evidence_sha256"]["cpu_raw"]==raw["cpu"]["file_sha256"] || error("CPU raw receipt hash mismatch")
    c["child_binding"]["evidence_sha256"]["gpu_raw"]==raw["gpu"]["file_sha256"] || error("GPU raw receipt hash mismatch")
    _validate_raw_replay_side!(raw["cpu"],sector,"full-N6 CPU raw replay")
    _validate_raw_replay_side!(raw["gpu"],sector,"full-N6 GPU raw replay")
    prefix=c["complete_prefix_replay"]; _exact(prefix,("cpu","gpu","agreed_cutoff_action","agreed_published_state_count"),"full-N6 complete-prefix replay")
    _validate_cutoff_replay_side!(prefix["cpu"],sector,"full-N6 CPU cutoff replay"); _validate_cutoff_replay_side!(prefix["gpu"],sector,"full-N6 GPU cutoff replay")
    prefix["cpu"]["cutoff_action"]==prefix["gpu"]["cutoff_action"]==prefix["agreed_cutoff_action"] &&
        prefix["cpu"]["published_state_count"]==prefix["gpu"]["published_state_count"]==published || error("full-N6 cutoff replay agreement mismatch")
    for key in ("cpu_refinement","gpu_refinement"); _validate_refinement!(c[key],"full-N6 aggregate $key") end
    _float(c["direct_eigenvalue_relative_error"]) && 0<=c["direct_eigenvalue_relative_error"]<=1e-8 || error("full-N6 aggregate direct eigenvalue gate failed")
    _validate_projector!(c["direct_projector"],"full-N6 aggregate direct projector";limit=1e-6,expected_count=published)
    for (binding_key,binary_key) in (("cpu_published","cpu_binary"),("gpu_published","gpu_binary"),("cpu_oversolve","cpu_oversolve"),("gpu_oversolve","gpu_oversolve"))
        c["child_binding"]["evidence_sha256"][binding_key]==c[binary_key]["file_sha256"] || error("full-N6 aggregate binary receipt hash mismatch: $binding_key")
    end
    c
end

function validate_full_n6_sector_aggregate!(a::AbstractDict)
    _exact(a,("schema_version","status","sector","backend_id","namespace","contract_sha256","phase1_o5_contract_sha256","provenance","input_identity","children","repeat_comparisons","failures"),"full-N6 sector aggregate")
    tag=a["sector"]; tag in FULL_N6_SECTOR_ORDER || error("sector aggregate sector invalid")
    for (k,v) in (("schema_version","phase1b-full-n6-repeat-sector-aggregate-v1"),("backend_id",full_n6_backend_id),("namespace",full_n6_namespace),("contract_sha256",FULL_N6_CONTRACT_SHA256),("phase1_o5_contract_sha256",PHASE1_O5_CONTRACT_SHA256)); _expect(a,k,v,"full-N6 sector aggregate") end
    _validate_aggregate_provenance!(a["provenance"],"full-N6 sector aggregate provenance")
    _assert_sector_identity!(a["input_identity"],tag); a["status"] in ("computed_unvalidated","failed") && a["children"] isa AbstractVector && a["repeat_comparisons"] isa AbstractVector && a["failures"] isa AbstractVector || error("sector aggregate structure malformed")
    if a["status"]=="computed_unvalidated"
        isempty(a["failures"]) || error("successful sector aggregate has failures")
        sector=full_n6_sector_contract(tag)
        foreach(c->_validate_aggregate_child!(c,sector),a["children"])
        validate_full_n6_exact_children!(a["children"];sector=tag); validate_full_n6_comparisons!(a["repeat_comparisons"],a["children"];sector=tag)
        invocations=[c["process_identity"]["invocation_uuid"] for c in a["children"]]; length(unique(invocations))==6 || error("sector aggregate invocation UUIDs are not unique")
        triples=[(c["process_identity"]["pid"],c["process_identity"]["started_utc"],c["process_identity"]["invocation_uuid"]) for c in a["children"]]
        length(unique(triples))==6 || error("sector process invocation tuples are not unique")
        length(unique(c["process_identity"]["cuda_uuid"] for c in a["children"]))==1 || error("sector aggregate CUDA UUID changed")
        actions=unique((c["complete_prefix_replay"]["agreed_cutoff_action"],c["complete_prefix_replay"]["agreed_published_state_count"]) for c in a["children"])
        length(actions)==1 || error("six sector children disagree on complete-prefix action/count")
        ordered=sort(a["children"];by=c->_utc_instant(c["process_identity"]["started_utc"],"sector child start"))
        all(_utc_instant(ordered[i]["process_identity"]["ended_utc"],"sector child end")<=_utc_instant(ordered[i+1]["process_identity"]["started_utc"],"sector child start") for i in 1:5) || error("sector child process intervals overlap")
        all(c->c["child_binding"]["source_manifest_sha256"]==a["provenance"]["source_manifest_sha256"],a["children"]) || error("sector source manifest changed")
        all(c->c["child_binding"]["git_head"]==a["provenance"]["git_head"] && c["child_binding"]["git_branch"]==a["provenance"]["git_branch"] && isempty(c["child_binding"]["git_status"]),a["children"]) || error("sector child/aggregate Git provenance differs")
    else
        !isempty(a["failures"]) || error("failed sector aggregate lacks failure")
    end
    a
end

function validate_full_n6_aggregate!(a::AbstractDict)
    _exact(a,("schema_version","status","backend_id","namespace","contract_sha256","phase1_o5_contract_sha256","provenance","input_identity","sector_aggregates","children","repeat_comparisons","exact_set_summary","failures"),"full-N6 aggregate")
    for (k,v) in (("schema_version","phase1b-full-n6-repeat-aggregate-v1"),("backend_id",full_n6_backend_id),("namespace",full_n6_namespace),("contract_sha256",FULL_N6_CONTRACT_SHA256),("phase1_o5_contract_sha256",PHASE1_O5_CONTRACT_SHA256)); _expect(a,k,v,"full-N6 aggregate") end
    _validate_aggregate_provenance!(a["provenance"],"full-N6 top aggregate provenance")
    all(a[k] isa AbstractVector for k in ("input_identity","sector_aggregates","children","repeat_comparisons","failures")) && a["exact_set_summary"] isa AbstractDict || error("full-N6 aggregate structure malformed")
    if a["status"]=="computed_unvalidated"
        isempty(a["failures"]) && length(a["sector_aggregates"])==7 && length(a["input_identity"])==7 || error("successful full-N6 aggregate sector set incomplete")
        [s["sector"] for s in a["sector_aggregates"]]==collect(FULL_N6_SECTOR_ORDER) || error("full-N6 sector aggregate order/set mismatch")
        all(validate_full_n6_sector_aggregate!(s)===s && s["status"]=="computed_unvalidated" for s in a["sector_aggregates"]) || error("full-N6 child sector aggregate failed")
        for (identity,tag) in zip(a["input_identity"],FULL_N6_SECTOR_ORDER); _assert_sector_identity!(identity,tag) end
        expected_identities=[s["input_identity"] for s in a["sector_aggregates"]]
        expected_children=Any[]; expected_comparisons=Any[]
        foreach(s->(append!(expected_children,s["children"]);append!(expected_comparisons,s["repeat_comparisons"])),a["sector_aggregates"])
        _strict_equal(a["input_identity"],expected_identities) || error("full-N6 top input identities differ from sector aggregates")
        _strict_equal(a["children"],expected_children) || error("full-N6 top children differ from sector aggregates")
        _strict_equal(a["repeat_comparisons"],expected_comparisons) || error("full-N6 top comparisons differ from sector aggregates")
        all(s->_strict_equal(s["provenance"],a["provenance"]),a["sector_aggregates"]) || error("full-N6 sector/top provenance differs")
        validate_full_n6_exact_children!(a["children"]); validate_full_n6_comparisons!(a["repeat_comparisons"],a["children"])
        invocations=[c["process_identity"]["invocation_uuid"] for c in a["children"]]; length(unique(invocations))==42 || error("full-N6 invocation UUID count mismatch")
        length(unique(c["process_identity"]["cuda_uuid"] for c in a["children"]))==1 || error("full-N6 CUDA UUID changed")
        ordered=sort(a["children"];by=c->_utc_instant(c["process_identity"]["started_utc"],"full-N6 child start"))
        all(_utc_instant(ordered[i]["process_identity"]["ended_utc"],"full-N6 child end")<=_utc_instant(ordered[i+1]["process_identity"]["started_utc"],"full-N6 child start") for i in 1:41) || error("full-N6 child process intervals overlap")
        all(c->c["child_binding"]["source_manifest_sha256"]==a["provenance"]["source_manifest_sha256"] && c["child_binding"]["git_head"]==a["provenance"]["git_head"] && c["child_binding"]["git_branch"]==a["provenance"]["git_branch"] && isempty(c["child_binding"]["git_status"]),a["children"]) || error("full-N6 child/top provenance differs")
        summary=a["exact_set_summary"]; _exact(summary,("sector_count","child_count","within_mode_comparison_count","cross_mode_comparison_count","comparison_count","distinct_invocation_uuid_count","cuda_uuid"),"full-N6 exact-set summary")
        expected=Dict("sector_count"=>7,"child_count"=>42,"within_mode_comparison_count"=>42,"cross_mode_comparison_count"=>63,"comparison_count"=>105,"distinct_invocation_uuid_count"=>42,"cuda_uuid"=>first(a["children"])["process_identity"]["cuda_uuid"])
        _strict_equal(summary,expected) || error("full-N6 exact-set summary mismatch")
    else
        !isempty(a["failures"]) || error("failed full-N6 aggregate lacks failure")
    end
    a
end

_json_object(path::AbstractString)=begin
    isfile(path) || error("JSON artifact missing: $path")
    value=B.parse_phase1b_json(read(path,String))
    value isa AbstractDict || error("JSON artifact root must be an object: $path")
    value
end

_relative_slash(parts...)=replace(joinpath(parts...), '\\'=>'/')

function _binary_replay_summary(parsed,kind)
    Dict("payload_kind"=>kind,"file_sha256"=>parsed["file_sha256"],"payload_sha256"=>parsed["payload_sha256"],
        "identity_digest"=>parsed["identity_digest"],"byte_count"=>parsed["byte_count"],"count"=>parsed["count"],
        "dimension"=>parsed["dimension"])
end

function _cutoff_replay(prefix)
    Dict("cutoff_action"=>prefix.cutoff_action,"published_state_count"=>prefix.validated_state_count,
        "excluded_cutoff_cluster"=>prefix.excluded_cutoff_cluster)
end

"""Rebuild the canonical published eigensystem from persisted pre-refinement evidence."""
function _replay_refined_prefix(raw, published, prefix, hmat, l2mat, c2mat, side::AbstractString)
    values=copy(raw["values"][prefix.indices])
    vectors=copy(raw["vectors"][:,prefix.indices])
    levels,refinement=C.refine_eigensystem!(values,vectors,hmat,l2mat,c2mat)
    _ev_payload_sha(values,vectors,nothing)==published["payload_sha256"] ||
        error("full-N6 $side raw-prefix refinement does not reproduce the published binary payload")
    return values,vectors,levels,refinement
end

function _comparison_identity(entry)
    Dict("sector"=>entry["sector"],"mode"=>entry["mode"],"repeat_index"=>entry["repeat_index"],
        "invocation_uuid"=>entry["process_identity"]["invocation_uuid"])
end

function _validate_full_n6_child_artifacts(receipt_path::String,tag::String,run_root::String,model,A,
    source_manifest,aggregate_provenance::AbstractDict)
    source_manifest_sha=aggregate_provenance["source_manifest_sha256"]
    receipt=_json_object(receipt_path); validate_full_n6_child_receipt!(receipt)
    receipt["status"]=="computed_unvalidated" || error("full-N6 child receipt is not successful")
    mode=receipt["mode"]; repeat_index=receipt["repeat_index"]; child_leaf="$(mode)-$(repeat_index)"
    receipt["sector"]==tag || error("full-N6 receipt sector mismatch")
    child_dir=_real_direct_path(run_root,dirname(receipt_path),[tag,child_leaf])
    _real_direct_path(run_root,receipt_path,[tag,child_leaf,"child_receipt.json"];leaf="child_receipt.json")
    original=get(ENV,"FULLN6_ORIGINAL_WORKSPACE",""); effective=get(ENV,"FULLN6_EFFECTIVE_WORKSPACE","")
    !isempty(original) && realpath(receipt["original_workspace_path"])==realpath(original) || error("full-N6 original workspace binding mismatch")
    !isempty(effective) && realpath(receipt["effective_launch_workspace_path"])==realpath(effective) || error("full-N6 effective workspace binding mismatch")

    component_path=joinpath(child_dir,receipt["component_relative_path"])
    _real_direct_path(run_root,component_path,[tag,child_leaf,"phase1b_full_n6_repeat_child.json"];leaf="phase1b_full_n6_repeat_child.json")
    C.sha256_file(component_path)==receipt["component_sha256"] || error("full-N6 component hash mismatch")
    component=_json_object(component_path); validate_full_n6_child!(component)
    component["status"]==receipt["component_status"]=="computed_unvalidated" || error("full-N6 component/receipt status mismatch")
    component["sector"]==tag && component["mode"]==mode && component["repeat_index"]==repeat_index || error("full-N6 component/receipt child identity mismatch")
    _strict_equal(component["environment"]["process_identity"],receipt["process_identity"]) || error("full-N6 component/receipt process identity mismatch")
    component["repeat_identity"]["invocation_uuid"]==receipt["invocation_uuid"] || error("full-N6 invocation UUID binding mismatch")
    _strict_equal(component["environment"]["source_manifest"],source_manifest) || error("full-N6 child source manifest differs from launcher manifest")
    provenance=component["environment"]["project_provenance"]
    provenance["source_manifest_sha256"]==source_manifest_sha && isempty(provenance["git_status"]) || error("full-N6 child provenance is dirty or unbound")
    provenance["git_head"]==aggregate_provenance["git_head"] && provenance["git_branch"]==aggregate_provenance["git_branch"] || error("full-N6 child/aggregate Git provenance mismatch")

    telemetry_path=joinpath(child_dir,receipt["telemetry_relative_path"])
    _real_direct_path(run_root,telemetry_path,[tag,child_leaf,"external_gpu_telemetry.json"];leaf="external_gpu_telemetry.json")
    C.sha256_file(telemetry_path)==receipt["telemetry_sha256"] || error("full-N6 telemetry hash mismatch")
    _strict_equal(_json_object(telemetry_path),receipt["telemetry"]) || error("full-N6 telemetry payload mismatch")
    component["memory_preflight"]["gate"]["baseline_used_bytes"]==round(Int,receipt["telemetry"]["prelaunch_baseline"]["used_mib"]*2^20) || error("full-N6 memory preflight is not bound to external prelaunch telemetry")
    for (leaf,key) in (("stdout.log","stdout_sha256"),("stderr.log","stderr_sha256"))
        path=joinpath(child_dir,leaf); _real_direct_path(run_root,path,[tag,child_leaf,leaf];leaf=leaf)
        C.sha256_file(path)==receipt[key] || error("full-N6 $leaf hash mismatch")
    end

    sector=full_n6_sector_contract(tag); published=component["row"]["cpu"]["cutoff"]["published_state_count"]
    parsed=Dict{String,Any}()
    for kind in FULL_N6_PAYLOAD_KINDS
        claim=component["published_evidence"][kind]
        claim["file_sha256"]==receipt["evidence_sha256"][kind] || error("full-N6 component/receipt evidence hash mismatch: $kind")
        leaf=FULL_N6_EVIDENCE_LEAVES[kind]; path=joinpath(child_dir,leaf)
        _real_direct_path(run_root,path,[tag,child_leaf,leaf];leaf=leaf)
        expected=_evidence_identity(kind,tag,mode,repeat_index,receipt["process_identity"]["cuda_uuid"],published)
        item=endswith(kind,"oversolve") ? read_full_n6_oversolve(path;expected_identity=expected,expected_file_sha256=claim["file_sha256"]) :
            read_full_n6_evidence(path;expected_identity=expected,expected_file_sha256=claim["file_sha256"])
        for key in ("file_sha256","payload_sha256","identity_digest","byte_count","dimension","count")
            item[key]==claim[key] || error("full-N6 component/binary $key mismatch: $kind")
        end
        item["convergence_info"]==claim["convergence_info"] || error("full-N6 component/binary ConvergenceInfo mismatch: $kind")
        parsed[kind]=item
    end
    parsed["cpu_raw"]["count"]==parsed["cpu_oversolve"]["count"] && parsed["gpu_raw"]["count"]==parsed["gpu_oversolve"]["count"] || error("full-N6 raw/oversolve count mismatch")
    parsed["cpu_raw"]["values"]==parsed["cpu_oversolve"]["values"] && parsed["gpu_raw"]["values"]==parsed["gpu_oversolve"]["values"] || error("full-N6 raw/oversolve eigenvalues differ")

    cpu_prefix=full_n6_complete_prefix(parsed["cpu_oversolve"]["values"],sector["comparison_state_limit"])
    gpu_prefix=full_n6_complete_prefix(parsed["gpu_oversolve"]["values"],sector["comparison_state_limit"])
    cpu_prefix.cutoff_action==gpu_prefix.cutoff_action && cpu_prefix.validated_state_count==gpu_prefix.validated_state_count==published || error("full-N6 independently replayed cutoff disagrees")
    parsed["cpu_published"]["count"]==parsed["gpu_published"]["count"]==published || error("full-N6 published binary count disagrees with cutoff")

    cpu_raw_residuals=B._raw_residuals(A,parsed["cpu_raw"]["values"],parsed["cpu_raw"]["vectors"])
    gpu_raw_residuals=B._raw_residuals(A,parsed["gpu_raw"]["values"],parsed["gpu_raw"]["vectors"])
    cpu_raw_h=maximum(cpu_raw_residuals)
    gpu_raw_h=maximum(gpu_raw_residuals)
    cpu_raw_gram=norm(parsed["cpu_raw"]["vectors"]'*parsed["cpu_raw"]["vectors"]-I,2)
    gpu_raw_gram=norm(parsed["gpu_raw"]["vectors"]'*parsed["gpu_raw"]["vectors"]-I,2)
    max(cpu_raw_h,gpu_raw_h)<=1e-6 && max(cpu_raw_gram,gpu_raw_gram)<=1e-10 || error("full-N6 raw replay gate failed")
    _,_,cpu_levels,cpu_refinement=_replay_refined_prefix(
        parsed["cpu_raw"],parsed["cpu_published"],cpu_prefix,model.hmat,model.l2mat,model.c2mat,"cpu")
    _,_,gpu_levels,gpu_refinement=_replay_refined_prefix(
        parsed["gpu_raw"],parsed["gpu_published"],gpu_prefix,model.hmat,model.l2mat,model.c2mat,"gpu")
    gpu_refinement["max_h_residual"]<=max(10*cpu_refinement["max_h_residual"],1e-8) || error("full-N6 replayed GPU refined H residual gate failed")
    direct_error=C.Phase0Common.eigenvalue_error(sort(parsed["cpu_published"]["values"]),sort(parsed["gpu_published"]["values"]))
    direct_error<=1e-8 || error("full-N6 replayed direct eigenvalue gate failed")
    direct_projector=C.labelled_projector_comparison(cpu_levels,gpu_levels;sine_tol=1e-6)

    row=component["row"]
    for (side,prefix,raw_residuals,raw_h,raw_gram,refinement,parsed_raw) in
            (("cpu",cpu_prefix,cpu_raw_residuals,cpu_raw_h,cpu_raw_gram,cpu_refinement,parsed["cpu_raw"]),
             ("gpu",gpu_prefix,gpu_raw_residuals,gpu_raw_h,gpu_raw_gram,gpu_refinement,parsed["gpu_raw"]))
        solve=row[side]
        replayed_cutoff=Dict("comparison_state_limit"=>sector["comparison_state_limit"],
            "published_state_count"=>prefix.validated_state_count,"cutoff_action"=>prefix.cutoff_action,
            "excluded_cutoff_cluster"=>prefix.excluded_cutoff_cluster,"energy_cluster_tolerance"=>1e-9)
        _strict_equal(solve["cutoff"],replayed_cutoff) || error("full-N6 $side component cutoff differs from binary replay")
        _strict_equal(solve["raw_h_residuals"],raw_residuals) && solve["raw_max_h_residual"]==raw_h &&
            solve["raw_gram_operator_norm"]==raw_gram || error("full-N6 $side component raw metrics differ from binary replay")
        _strict_equal(solve["convergence_info"],_convergence_report(parsed_raw["_convergence"])) || error("full-N6 $side component ConvergenceInfo differs from binary replay")
        _strict_equal(solve["refinement"],refinement) || error("full-N6 $side component refinement differs from binary replay")
    end
    row["gpu"]["actual_eigenvalue_relative_error"]==direct_error || error("full-N6 component direct eigenvalue error differs from binary replay")
    row["gpu"]["applied_gpu_residual_limit"]==max(10*cpu_refinement["max_h_residual"],1e-8) || error("full-N6 component GPU residual limit differs from binary replay")
    _strict_equal(row["cpu_gpu_labelled_projector_comparison"],direct_projector) || error("full-N6 component direct projector differs from binary replay")

    binding=Dict("sector"=>tag,"mode"=>mode,"repeat_index"=>repeat_index,"invocation_uuid"=>receipt["invocation_uuid"],
        "directory_relative_path"=>_relative_slash(tag,child_leaf),
        "component_relative_path"=>_relative_slash(tag,child_leaf,"phase1b_full_n6_repeat_child.json"),
        "component_sha256"=>receipt["component_sha256"],"receipt_relative_path"=>_relative_slash(tag,child_leaf,"child_receipt.json"),
        "receipt_sha256"=>C.sha256_file(receipt_path),"process_identity"=>receipt["process_identity"],
        "evidence_sha256"=>receipt["evidence_sha256"],"source_manifest_sha256"=>source_manifest_sha,
        "git_head"=>provenance["git_head"],"git_branch"=>provenance["git_branch"],"git_status"=>provenance["git_status"])
    entry=Dict("sector"=>tag,"mode"=>mode,"repeat_index"=>repeat_index,"process_identity"=>receipt["process_identity"],
        "child_binding"=>binding,"cpu_binary"=>_binary_replay_summary(parsed["cpu_published"],"cpu_published"),
        "gpu_binary"=>_binary_replay_summary(parsed["gpu_published"],"gpu_published"),
        "cpu_oversolve"=>_binary_replay_summary(parsed["cpu_oversolve"],"cpu_oversolve"),
        "gpu_oversolve"=>_binary_replay_summary(parsed["gpu_oversolve"],"gpu_oversolve"),
        "raw_replay"=>Dict("cpu"=>Dict("count"=>parsed["cpu_raw"]["count"],"file_sha256"=>parsed["cpu_raw"]["file_sha256"],
            "payload_sha256"=>parsed["cpu_raw"]["payload_sha256"],"identity_digest"=>parsed["cpu_raw"]["identity_digest"],
            "max_h_residual"=>cpu_raw_h,"gram_operator_norm"=>cpu_raw_gram),
            "gpu"=>Dict("count"=>parsed["gpu_raw"]["count"],"file_sha256"=>parsed["gpu_raw"]["file_sha256"],
            "payload_sha256"=>parsed["gpu_raw"]["payload_sha256"],"identity_digest"=>parsed["gpu_raw"]["identity_digest"],
            "max_h_residual"=>gpu_raw_h,"gram_operator_norm"=>gpu_raw_gram)),
        "complete_prefix_replay"=>Dict("cpu"=>_cutoff_replay(cpu_prefix),"gpu"=>_cutoff_replay(gpu_prefix),
            "agreed_cutoff_action"=>cpu_prefix.cutoff_action,"agreed_published_state_count"=>published),
        "cpu_refinement"=>cpu_refinement,"gpu_refinement"=>gpu_refinement,
        "direct_eigenvalue_relative_error"=>direct_error,"direct_projector"=>direct_projector,
        "_gpu_values"=>parsed["gpu_published"]["values"],"_gpu_levels"=>gpu_levels)
    _validate_aggregate_child!(Dict(k=>v for (k,v) in entry if !startswith(k,"_")),sector)
    entry
end

function _repeat_comparisons(entries,tag,failures)
    comparisons=Any[]
    length(entries)==6 || return comparisons
    sort!(entries;by=_pair_order)
    for j in 2:6, i in 1:j-1
        left,right=entries[i],entries[j]
        try
            spread=maximum(abs.(sort(left["_gpu_values"])-sort(right["_gpu_values"])))
            spread<=1e-10 || error("pairwise GPU eigenvalue spread exceeds 1e-10")
            projector=C.labelled_projector_comparison(left["_gpu_levels"],right["_gpu_levels"];sine_tol=1e-7)
            push!(comparisons,Dict("sector"=>tag,"kind"=>(left["mode"]==right["mode"] ? "within_mode" : "cross_mode"),
                "left"=>_comparison_identity(left),"right"=>_comparison_identity(right),
                "eigenvalue_spread"=>spread,"labelled_projector"=>projector))
        catch err
            left_label="$(left["mode"])-$(left["repeat_index"])"
            right_label="$(right["mode"])-$(right["repeat_index"])"
            push!(failures,"pair $left_label/$right_label: "*sprint(showerror,err,catch_backtrace()))
        end
    end
    comparisons
end

function aggregate_full_n6_sector(child_receipts::Vector{String};sector_tag::AbstractString,output_dir::AbstractString)
    tag=String(sector_tag); tag in FULL_N6_SECTOR_ORDER || error("full-N6 sector aggregate tag invalid")
    require_full_n6_contract(); C.require_contract(expected_sha256=PHASE1_O5_CONTRACT_SHA256)
    length(child_receipts)==6 || error("full-N6 sector aggregate requires exactly six child receipts")
    run_root=dirname(abspath(output_dir)); _real_direct_path(run_root,output_dir,[tag])
    source_manifest=_verified_source_manifest(); source_manifest_sha=get(ENV,"FULLN6_SOURCE_MANIFEST_SHA256","")
    provenance=_aggregate_provenance(source_manifest_sha); _validate_aggregate_provenance!(provenance,"full-N6 sector aggregate current provenance")
    cpu,A,identity=_build_independent_sector(tag); entries=Any[]; failures=String[]
    for path in child_receipts
        try
            push!(entries,_validate_full_n6_child_artifacts(abspath(path),tag,run_root,cpu,A,source_manifest,provenance))
        catch err
            push!(failures,"child=$(abspath(path)): "*sprint(showerror,err,catch_backtrace()))
        end
    end
    comparisons=Any[]
    try
        validate_full_n6_exact_children!(entries;sector=tag)
        comparisons=_repeat_comparisons(entries,tag,failures)
        length(comparisons)==15 || error("full-N6 sector aggregate requires exactly 15 comparisons")
        actions=unique((e["complete_prefix_replay"]["agreed_cutoff_action"],e["complete_prefix_replay"]["agreed_published_state_count"]) for e in entries)
        length(actions)==1 || error("six full-N6 sector children disagree on cutoff action/count")
    catch err
        push!(failures,sprint(showerror,err,catch_backtrace()))
    end
    for entry in entries; pop!(entry,"_gpu_values",nothing); pop!(entry,"_gpu_levels",nothing) end
    sort!(entries;by=_pair_order)
    aggregate=Dict("schema_version"=>"phase1b-full-n6-repeat-sector-aggregate-v1",
        "status"=>isempty(failures) ? "computed_unvalidated" : "failed","sector"=>tag,
        "backend_id"=>full_n6_backend_id,"namespace"=>full_n6_namespace,"contract_sha256"=>FULL_N6_CONTRACT_SHA256,
        "phase1_o5_contract_sha256"=>PHASE1_O5_CONTRACT_SHA256,"provenance"=>provenance,"input_identity"=>identity,
        "children"=>entries,"repeat_comparisons"=>comparisons,"failures"=>failures)
    validate_full_n6_sector_aggregate!(aggregate)
    C.write_json(joinpath(output_dir,"phase1b_full_n6_repeat_sector_aggregate.json"),aggregate)
    isempty(failures) || error("full-N6 sector aggregate failed")
    aggregate
end

function aggregate_full_n6_top(sector_aggregate_paths::Vector{String};output_dir::AbstractString)
    require_full_n6_contract(); C.require_contract(expected_sha256=PHASE1_O5_CONTRACT_SHA256); _verified_source_manifest()
    provenance=_aggregate_provenance(get(ENV,"FULLN6_SOURCE_MANIFEST_SHA256","")); _validate_aggregate_provenance!(provenance,"full-N6 top aggregate current provenance")
    length(sector_aggregate_paths)==7 || error("full-N6 top aggregate requires exactly seven sector aggregates")
    run_root=abspath(output_dir); _real_direct_path(run_root,run_root,String[])
    sectors=Any[]; failures=String[]
    for path in sector_aggregate_paths
        try
            aggregate=_json_object(path); tag=aggregate["sector"]
            tag in FULL_N6_SECTOR_ORDER || error("unknown full-N6 sector aggregate")
            _real_direct_path(run_root,path,[tag,"phase1b_full_n6_repeat_sector_aggregate.json"];leaf="phase1b_full_n6_repeat_sector_aggregate.json")
            validate_full_n6_sector_aggregate!(aggregate); aggregate["status"]=="computed_unvalidated" || error("sector aggregate is not successful")
            _strict_equal(aggregate["provenance"],provenance) || error("sector aggregate provenance differs from current top aggregate")
            push!(sectors,aggregate)
        catch err
            push!(failures,"sector aggregate=$(abspath(path)): "*sprint(showerror,err,catch_backtrace()))
        end
    end
    sort!(sectors;by=s->findfirst(==(s["sector"]),FULL_N6_SECTOR_ORDER))
    children=Any[]; comparisons=Any[]
    foreach(s->(append!(children,s["children"]);append!(comparisons,s["repeat_comparisons"])),sectors)
    summary=Dict("sector_count"=>length(sectors),"child_count"=>length(children),
        "within_mode_comparison_count"=>count(c->get(c,"kind",nothing)=="within_mode",comparisons),
        "cross_mode_comparison_count"=>count(c->get(c,"kind",nothing)=="cross_mode",comparisons),
        "comparison_count"=>length(comparisons),"distinct_invocation_uuid_count"=>length(unique(c["process_identity"]["invocation_uuid"] for c in children)),
        "cuda_uuid"=>isempty(children) ? "unavailable" : first(children)["process_identity"]["cuda_uuid"])
    aggregate=Dict("schema_version"=>"phase1b-full-n6-repeat-aggregate-v1",
        "status"=>isempty(failures) ? "computed_unvalidated" : "failed","backend_id"=>full_n6_backend_id,
        "namespace"=>full_n6_namespace,"contract_sha256"=>FULL_N6_CONTRACT_SHA256,
        "phase1_o5_contract_sha256"=>PHASE1_O5_CONTRACT_SHA256,"provenance"=>provenance,"input_identity"=>[s["input_identity"] for s in sectors],
        "sector_aggregates"=>sectors,"children"=>children,"repeat_comparisons"=>comparisons,
        "exact_set_summary"=>summary,"failures"=>failures)
    validate_full_n6_aggregate!(aggregate)
    C.write_json(joinpath(output_dir,"phase1b_full_n6_repeat_aggregate.json"),aggregate)
    isempty(failures) || error("full-N6 top aggregate failed")
    aggregate
end

function _validate_source_manifest_object!(manifest)
    _exact(manifest,("schema_version","entries"),"full-N6 final source manifest")
    _expect(manifest,"schema_version","phase1b-full-n6-source-manifest-v1","full-N6 final source manifest")
    manifest["entries"] isa AbstractVector && !isempty(manifest["entries"]) || error("full-N6 final source manifest entries missing")
    labels=String[]
    for entry in manifest["entries"]
        _exact(entry,("label","path","sha256"),"full-N6 final source entry")
        all(_string(entry[k]) for k in ("label","path")) && _sha(entry["sha256"]) || error("full-N6 final source entry malformed")
        push!(labels,entry["label"])
    end
    length(unique(labels))==length(labels) || error("full-N6 final source labels duplicated")
    Set(labels)==FULL_N6_SOURCE_LABELS || error("full-N6 final source labels differ from exact launcher set")
    bylabel=Dict(e["label"]=>e["sha256"] for e in manifest["entries"])
    for (label,digest) in FULL_N6_IMMUTABLE_RUNTIME_LABELS
        bylabel[label]==digest || error("full-N6 final immutable source hash mismatch: $label")
    end
    manifest
end

function _validate_final_child_binding!(binding,receipt)
    _exact(binding,("sector","mode","repeat_index","relative_path","sha256"),"full-N6 final child receipt binding")
    for key in ("sector","mode","repeat_index"); _expect(binding,key,receipt[key],"full-N6 final child receipt binding") end
    child_leaf="$(receipt["mode"])-$(receipt["repeat_index"])"
    _expect(binding,"relative_path",_relative_slash(receipt["sector"],child_leaf,"child_receipt.json"),"full-N6 final child receipt binding")
    _sha(binding["sha256"]) || error("full-N6 final child receipt binding hash malformed")
    binding
end

function _validate_sector_binding!(binding)
    _exact(binding,("sector","relative_path","sha256","exit_code","status","schema_version","stdout_relative_path","stdout_sha256","stderr_relative_path","stderr_sha256"),"full-N6 final sector binding")
    tag=binding["sector"]; tag in FULL_N6_SECTOR_ORDER || error("full-N6 final sector binding tag invalid")
    _expect(binding,"relative_path",_relative_slash(tag,"phase1b_full_n6_repeat_sector_aggregate.json"),"full-N6 final sector binding")
    _expect(binding,"stdout_relative_path",_relative_slash(tag,"sector_aggregate_stdout.log"),"full-N6 final sector binding")
    _expect(binding,"stderr_relative_path",_relative_slash(tag,"sector_aggregate_stderr.log"),"full-N6 final sector binding")
    _int(binding["exit_code"]) && binding["status"] in ("computed_unvalidated","failed","missing","unreadable") &&
        binding["schema_version"] in ("phase1b-full-n6-repeat-sector-aggregate-v1","missing","unreadable") &&
        all(_sha(binding[k]) for k in ("stdout_sha256","stderr_sha256")) &&
        (isempty(binding["sha256"]) || _sha(binding["sha256"])) || error("full-N6 final sector binding malformed")
    binding
end

function _validate_top_binding!(binding)
    _exact(binding,("relative_path","sha256","exit_code","status","schema_version","stdout_relative_path","stdout_sha256","stderr_relative_path","stderr_sha256"),"full-N6 final aggregate binding")
    for (key,value) in (("relative_path","phase1b_full_n6_repeat_aggregate.json"),("stdout_relative_path","aggregate_stdout.log"),("stderr_relative_path","aggregate_stderr.log")); _expect(binding,key,value,"full-N6 final aggregate binding") end
    _int(binding["exit_code"]) && binding["status"] in ("computed_unvalidated","failed","missing","unreadable") &&
        binding["schema_version"] in ("phase1b-full-n6-repeat-aggregate-v1","missing","unreadable") &&
        all(_sha(binding[k]) for k in ("stdout_sha256","stderr_sha256")) &&
        (isempty(binding["sha256"]) || _sha(binding["sha256"])) || error("full-N6 final aggregate binding malformed")
    binding
end

function validate_full_n6_receipt!(d::AbstractDict;run_root::Union{Nothing,AbstractString}=nothing)
    _exact(d,("schema_version","status","diagnostic_dirty","backend_id","namespace","contract_sha256","phase1_o5_contract_sha256","git_head","git_branch","git_status","original_workspace_path","effective_launch_workspace_path","source_manifest_relative_path","source_manifest_sha256","source_manifest","children","child_receipt_bindings","sector_aggregate_bindings","aggregate_binding"),"full-N6 final receipt")
    for (key,value) in (("schema_version","phase1b-full-n6-repeat-receipt-v1"),("backend_id",full_n6_backend_id),("namespace",full_n6_namespace),("contract_sha256",FULL_N6_CONTRACT_SHA256),("phase1_o5_contract_sha256",PHASE1_O5_CONTRACT_SHA256),("source_manifest_relative_path","launcher_source_manifest.json")); _expect(d,key,value,"full-N6 final receipt") end
    d["status"] in ("computed_unvalidated","failed") && d["diagnostic_dirty"] isa Bool && occursin(r"^[0-9a-f]{40}$",d["git_head"]) &&
        _string(d["git_branch"]) && d["git_status"] isa AbstractVector && all(x->x isa AbstractString,d["git_status"]) &&
        all(_string(d[k]) for k in ("original_workspace_path","effective_launch_workspace_path")) && _sha(d["source_manifest_sha256"]) || error("full-N6 final receipt provenance malformed")
    _validate_source_manifest_object!(d["source_manifest"])
    if !isempty(get(ENV,"FULLN6_SOURCE_MANIFEST_PATH",""))
        d["source_manifest_sha256"]==get(ENV,"FULLN6_SOURCE_MANIFEST_SHA256","") || error("full-N6 final source-manifest SHA differs from launcher")
        _strict_equal(d["source_manifest"],_verified_source_manifest()) || error("full-N6 final source manifest differs from current launcher manifest")
        current=_aggregate_provenance(d["source_manifest_sha256"])
        current["git_head"]==d["git_head"] && current["git_branch"]==d["git_branch"] &&
            _strict_equal(current["git_status"],d["git_status"]) || error("full-N6 final receipt differs from current Git provenance")
    end
    all(d[k] isa AbstractVector for k in ("children","child_receipt_bindings","sector_aggregate_bindings")) || error("full-N6 final receipt arrays malformed")
    foreach(validate_full_n6_child_receipt!,d["children"]); foreach(_validate_sector_binding!,d["sector_aggregate_bindings"]); _validate_top_binding!(d["aggregate_binding"])
    validate_full_n6_exact_children!(d["children"])
    length(d["child_receipt_bindings"])==42 && length(d["sector_aggregate_bindings"])==7 || error("full-N6 final receipt binding set incomplete")
    binding_lookup=Dict((b["sector"],b["mode"],b["repeat_index"])=>b for b in d["child_receipt_bindings"])
    length(binding_lookup)==42 && Set(keys(binding_lookup))==Set(_child_key(c) for c in d["children"]) || error("full-N6 final child receipt bindings are not an exact bijection")
    for receipt in d["children"]; _validate_final_child_binding!(binding_lookup[_child_key(receipt)],receipt) end
    if d["status"]=="computed_unvalidated"
        d["diagnostic_dirty"]===false && isempty(d["git_status"]) || error("successful full-N6 final receipt is dirty")
        all(c->c["status"]=="computed_unvalidated",d["children"]) || error("successful full-N6 final receipt contains failed child")
        invocations=[c["process_identity"]["invocation_uuid"] for c in d["children"]]
        length(unique(invocations))==42 && length(unique(c["process_identity"]["cuda_uuid"] for c in d["children"]))==1 || error("full-N6 final process identity set invalid")
        [b["sector"] for b in d["sector_aggregate_bindings"]]==collect(FULL_N6_SECTOR_ORDER) || error("full-N6 final sector bindings out of order")
        all(b->b["exit_code"]==0 && b["status"]=="computed_unvalidated" && b["schema_version"]=="phase1b-full-n6-repeat-sector-aggregate-v1" && _sha(b["sha256"]),d["sector_aggregate_bindings"]) || error("successful full-N6 final sector binding failed")
        top=d["aggregate_binding"]; top["exit_code"]==0 && top["status"]=="computed_unvalidated" && top["schema_version"]=="phase1b-full-n6-repeat-aggregate-v1" && _sha(top["sha256"]) || error("successful full-N6 final aggregate binding failed")
    else
        any(c->c["status"]!="computed_unvalidated",d["children"]) || any(b->b["status"]!="computed_unvalidated",d["sector_aggregate_bindings"]) || d["aggregate_binding"]["status"]!="computed_unvalidated" || error("failed full-N6 final receipt lacks a failed artifact")
    end
    if run_root!==nothing
        root=realpath(String(run_root)); manifest_path=_real_direct_path(root,joinpath(root,d["source_manifest_relative_path"]),["launcher_source_manifest.json"];leaf="launcher_source_manifest.json")
        C.sha256_file(manifest_path)==d["source_manifest_sha256"] && _strict_equal(_json_object(manifest_path),d["source_manifest"]) || error("full-N6 final source-manifest file binding mismatch")
        for receipt in d["children"]
            key=_child_key(receipt); binding=only(filter(b->_child_key(b)==key,d["child_receipt_bindings"])); path=joinpath(root,split(binding["relative_path"],'/')...)
            child_leaf="$(receipt["mode"])-$(receipt["repeat_index"])"
            _real_direct_path(root,path,[receipt["sector"],child_leaf,"child_receipt.json"];leaf="child_receipt.json")
            C.sha256_file(path)==binding["sha256"] && _strict_equal(_json_object(path),receipt) || error("full-N6 final child receipt file binding mismatch")
            child_dir=dirname(path)
            component_path=joinpath(child_dir,receipt["component_relative_path"])
            if receipt["component_status"]=="missing"
                !ispath(component_path) && isempty(receipt["component_sha256"]) || error("full-N6 final missing child component binding mismatch")
            else
                _real_direct_path(root,component_path,[receipt["sector"],child_leaf,"phase1b_full_n6_repeat_child.json"];leaf="phase1b_full_n6_repeat_child.json")
                C.sha256_file(component_path)==receipt["component_sha256"] || error("full-N6 final child component hash mismatch")
            end
            telemetry_path=joinpath(child_dir,receipt["telemetry_relative_path"])
            _real_direct_path(root,telemetry_path,[receipt["sector"],child_leaf,"external_gpu_telemetry.json"];leaf="external_gpu_telemetry.json")
            C.sha256_file(telemetry_path)==receipt["telemetry_sha256"] &&
                _strict_equal(_json_object(telemetry_path),receipt["telemetry"]) || error("full-N6 final child telemetry binding mismatch")
            for (leaf,hashkey) in (("stdout.log","stdout_sha256"),("stderr.log","stderr_sha256"))
                log_path=joinpath(child_dir,leaf)
                _real_direct_path(root,log_path,[receipt["sector"],child_leaf,leaf];leaf=leaf)
                C.sha256_file(log_path)==receipt[hashkey] || error("full-N6 final child log hash mismatch: $leaf")
            end
            for kind in FULL_N6_PAYLOAD_KINDS
                leaf=FULL_N6_EVIDENCE_LEAVES[kind]
                evidence_path=joinpath(child_dir,leaf)
                if haskey(receipt["evidence_sha256"],kind)
                    _real_direct_path(root,evidence_path,[receipt["sector"],child_leaf,leaf];leaf=leaf)
                    C.sha256_file(evidence_path)==receipt["evidence_sha256"][kind] || error("full-N6 final child evidence hash mismatch: $kind")
                else
                    !ispath(evidence_path) || error("full-N6 final child contains unbound evidence: $kind")
                end
            end
        end
        if d["status"]=="computed_unvalidated"
        sector_files=Any[]
        for binding in d["sector_aggregate_bindings"]
            tag=binding["sector"]
            for (pathkey,hashkey,parts) in (("relative_path","sha256",[tag,"phase1b_full_n6_repeat_sector_aggregate.json"]),("stdout_relative_path","stdout_sha256",[tag,"sector_aggregate_stdout.log"]),("stderr_relative_path","stderr_sha256",[tag,"sector_aggregate_stderr.log"]))
                path=joinpath(root,split(binding[pathkey],'/')...); _real_direct_path(root,path,parts;leaf=last(parts)); C.sha256_file(path)==binding[hashkey] || error("full-N6 final sector artifact hash mismatch")
            end
            aggregate=_json_object(joinpath(root,split(binding["relative_path"],'/')...)); validate_full_n6_sector_aggregate!(aggregate)
            aggregate["sector"]==tag && aggregate["status"]==binding["status"] || error("full-N6 final sector aggregate payload binding mismatch")
            push!(sector_files,aggregate)
        end
        top=d["aggregate_binding"]
        for (pathkey,hashkey,parts) in (("relative_path","sha256",["phase1b_full_n6_repeat_aggregate.json"]),("stdout_relative_path","stdout_sha256",["aggregate_stdout.log"]),("stderr_relative_path","stderr_sha256",["aggregate_stderr.log"]))
            path=joinpath(root,split(top[pathkey],'/')...); _real_direct_path(root,path,parts;leaf=last(parts)); C.sha256_file(path)==top[hashkey] || error("full-N6 final aggregate artifact hash mismatch")
        end
        aggregate=_json_object(joinpath(root,top["relative_path"])); validate_full_n6_aggregate!(aggregate)
        aggregate["status"]==top["status"] || error("full-N6 final top aggregate status binding mismatch")
        sort!(sector_files;by=s->findfirst(==(s["sector"]),FULL_N6_SECTOR_ORDER))
        _strict_equal(aggregate["sector_aggregates"],sector_files) || error("full-N6 final top/sector aggregate payloads differ")
        aggregate_provenance=aggregate["provenance"]
        aggregate_provenance["source_manifest_sha256"]==d["source_manifest_sha256"] &&
            aggregate_provenance["git_head"]==d["git_head"] && aggregate_provenance["git_branch"]==d["git_branch"] &&
            _strict_equal(aggregate_provenance["git_status"],d["git_status"]) ||
            error("full-N6 final aggregate provenance binding mismatch")
        receipt_lookup=Dict(_child_key(r)=>r for r in d["children"])
        final_binding_lookup=Dict(_child_key(b)=>b for b in d["child_receipt_bindings"])
        aggregate_child_lookup=Dict(_child_key(c)=>c for c in aggregate["children"])
        length(receipt_lookup)==length(final_binding_lookup)==length(aggregate_child_lookup)==42 ||
            error("full-N6 final child graph contains duplicate identities")
        for key in keys(receipt_lookup)
            receipt=receipt_lookup[key]; final_binding=final_binding_lookup[key]; aggregate_child=aggregate_child_lookup[key]
            child_binding=aggregate_child["child_binding"]
            child_leaf=string(receipt["mode"],"-",receipt["repeat_index"])
            child_binding["receipt_relative_path"]==final_binding["relative_path"] &&
                child_binding["receipt_sha256"]==final_binding["sha256"] &&
                child_binding["component_relative_path"]==_relative_slash(receipt["sector"],child_leaf,receipt["component_relative_path"]) &&
                child_binding["component_sha256"]==receipt["component_sha256"] &&
                child_binding["invocation_uuid"]==receipt["invocation_uuid"] &&
                _strict_equal(child_binding["process_identity"],receipt["process_identity"]) &&
                _strict_equal(child_binding["evidence_sha256"],receipt["evidence_sha256"]) &&
                child_binding["source_manifest_sha256"]==d["source_manifest_sha256"] &&
                child_binding["git_head"]==d["git_head"] && child_binding["git_branch"]==d["git_branch"] &&
                isempty(child_binding["git_status"]) ||
                error("full-N6 final child/aggregate graph binding mismatch: $key")
        end
        else
            for binding in d["sector_aggregate_bindings"]
                tag=binding["sector"]
                for (pathkey,hashkey,parts) in (("stdout_relative_path","stdout_sha256",[tag,"sector_aggregate_stdout.log"]),
                        ("stderr_relative_path","stderr_sha256",[tag,"sector_aggregate_stderr.log"]))
                    path=joinpath(root,split(binding[pathkey],'/')...)
                    _real_direct_path(root,path,parts;leaf=last(parts))
                    C.sha256_file(path)==binding[hashkey] || error("failed full-N6 final sector log hash mismatch")
                end
                artifact_path=joinpath(root,split(binding["relative_path"],'/')...)
                if binding["status"]=="missing"
                    !ispath(artifact_path) && isempty(binding["sha256"]) || error("failed full-N6 missing sector binding is inconsistent")
                elseif binding["status"]=="unreadable"
                    _real_direct_path(root,artifact_path,[tag,"phase1b_full_n6_repeat_sector_aggregate.json"];leaf="phase1b_full_n6_repeat_sector_aggregate.json")
                    C.sha256_file(artifact_path)==binding["sha256"] || error("failed full-N6 unreadable sector hash mismatch")
                else
                    _real_direct_path(root,artifact_path,[tag,"phase1b_full_n6_repeat_sector_aggregate.json"];leaf="phase1b_full_n6_repeat_sector_aggregate.json")
                    C.sha256_file(artifact_path)==binding["sha256"] || error("failed full-N6 sector aggregate hash mismatch")
                    sector_payload=_json_object(artifact_path); validate_full_n6_sector_aggregate!(sector_payload)
                    sector_payload["status"]==binding["status"] || error("failed full-N6 sector aggregate status mismatch")
                end
            end
            top=d["aggregate_binding"]
            for (pathkey,hashkey,parts) in (("stdout_relative_path","stdout_sha256",["aggregate_stdout.log"]),
                    ("stderr_relative_path","stderr_sha256",["aggregate_stderr.log"]))
                path=joinpath(root,split(top[pathkey],'/')...)
                _real_direct_path(root,path,parts;leaf=last(parts))
                C.sha256_file(path)==top[hashkey] || error("failed full-N6 final aggregate log hash mismatch")
            end
            artifact_path=joinpath(root,top["relative_path"])
            if top["status"]=="missing"
                !ispath(artifact_path) && isempty(top["sha256"]) || error("failed full-N6 missing top binding is inconsistent")
            elseif top["status"]=="unreadable"
                _real_direct_path(root,artifact_path,["phase1b_full_n6_repeat_aggregate.json"];leaf="phase1b_full_n6_repeat_aggregate.json")
                C.sha256_file(artifact_path)==top["sha256"] || error("failed full-N6 unreadable top hash mismatch")
            else
                _real_direct_path(root,artifact_path,["phase1b_full_n6_repeat_aggregate.json"];leaf="phase1b_full_n6_repeat_aggregate.json")
                C.sha256_file(artifact_path)==top["sha256"] || error("failed full-N6 top aggregate hash mismatch")
                top_payload=_json_object(artifact_path); validate_full_n6_aggregate!(top_payload)
                top_payload["status"]==top["status"] || error("failed full-N6 top aggregate status mismatch")
            end
        end
    end
    d
end

function run_full_n6_child(;sector_tag::AbstractString,mode::Symbol,repeat_index::Int,invocation_uuid::AbstractString,output_dir::AbstractString)
    tag=String(sector_tag); tag in FULL_N6_SECTOR_ORDER || error("full-N6 child sector invalid")
    mode in (:analytic,:default_like) && repeat_index in 1:3 || error("full-N6 child mode/repeat invalid")
    inv=_normal_invocation_uuid(invocation_uuid); inv==_normal_invocation_uuid(get(ENV,"FULLN6_INVOCATION_UUID","")) || error("full-N6 invocation UUID env mismatch")
    started=get(ENV,"FULLN6_STARTED_UTC",""); isempty(started) && error("FULLN6_STARTED_UTC is required")
    run_root=dirname(dirname(abspath(output_dir))); _real_direct_path(run_root,output_dir,[tag,"$(mode)-$(repeat_index)"])
    failures=String[]; environment=Dict{String,Any}(); identity=Dict{String,Any}(); memory=Dict{String,Any}(); row=nothing
    stage="contract_validation"
    cuda_uuid="00000000-0000-0000-0000-000000000000"; process_identity=_process_identity(inv,started,cuda_uuid)
    try
        require_full_n6_contract(); C.require_contract(expected_sha256=PHASE1_O5_CONTRACT_SHA256)
        stage="cuda_preflight"
        CUDA.functional() || error("CUDA is not functional"); CUDA.allowscalar(false)
        Int(CUDA.deviceid(CUDA.device()))==0 || error("full-N6 route requires CUDA device ordinal zero")
        string(CUDA.name(CUDA.device()))=="NVIDIA GeForce RTX 4070" || error("full-N6 route requires NVIDIA GeForce RTX 4070")
        cuda_uuid=_normal_uuid(string(CUDA.uuid(CUDA.device()))); process_identity=_process_identity(inv,started,cuda_uuid)
        stage="source_manifest_verification"
        source_manifest=_verified_source_manifest(); source_manifest_sha=get(ENV,"FULLN6_SOURCE_MANIFEST_SHA256","")
        stage="sector_build"
        cpu,A,identity=_build_independent_sector(tag)
        stage="memory_preflight"
        projected=C.conservative_memory_estimate(A,identity["solve_states"];vectors=identity["krylovdim"]+identity["solve_states"]+16)
        _strict_equal(projected,_expected_full_n6_memory_estimate(identity)) || error("runtime memory estimator disagrees with the frozen full-N6 estimator")
        memory=Dict("estimate"=>projected,"gate"=>_full_n6_memory_gate(projected["conservative_total_bytes"];
            external_used_bytes=parse(Int,get(ENV,"FULLN6_EXTERNAL_USED_BYTES","0"))))
        stage="numerical_solve"
        row,before,after=_run_full_case(cpu,A,identity,mode,repeat_index,cuda_uuid)
        process_identity["ended_utc"]=C.utc_now()
        stage="project_provenance"
        project_provenance=_project_provenance(source_manifest_sha)
        stage="environment_assembly"
        environment=Dict("cuda_functional"=>true,"scalar_indexing_disabled"=>true,"cuda_uuid"=>cuda_uuid,
            "cuda_toolchain_stdio"=>FULL_N6_CUDA_STDIO_MODE,"process_identity"=>process_identity,
            "source_manifest"=>source_manifest,"versions"=>C.Phase0Common.package_versions(["FuzzifiED","CUDA","KrylovKit"]),
            "project_provenance"=>project_provenance,
            "in_process_memory"=>Dict("before"=>before,"after"=>after,"pinned_host_allocation_bytes"=>0))
        published=row["cpu"]["cutoff"]["published_state_count"]; smode=string(mode); evidence=Dict{String,Any}()
        stage="evidence_write"
        for (kind,values,vectors,conv) in (("cpu_published",row["_cpu_values"],row["_cpu_vectors"],nothing),
            ("gpu_published",row["_gpu_values"],row["_gpu_vectors"],nothing),
            ("cpu_raw",row["_cpu_raw_values"],row["_cpu_raw_vectors"],row["_cpu_convergence"]),
            ("gpu_raw",row["_gpu_raw_values"],row["_gpu_raw_vectors"],row["_gpu_convergence"]))
            evidence[kind]=write_full_n6_evidence(joinpath(output_dir,FULL_N6_EVIDENCE_LEAVES[kind]),values,vectors;
                payload_kind=kind,role=startswith(kind,"cpu_") ? "cpu" : "gpu",sector=tag,mode=smode,repeat_index=repeat_index,
                cuda_uuid=cuda_uuid,published_state_count=published,convergence_info=conv)
        end
        for (kind,values) in (("cpu_oversolve",row["_cpu_oversolve_values"]),("gpu_oversolve",row["_gpu_oversolve_values"]))
            evidence[kind]=write_full_n6_oversolve(joinpath(output_dir,FULL_N6_EVIDENCE_LEAVES[kind]),values;
                payload_kind=kind,role=startswith(kind,"cpu_") ? "cpu" : "gpu",sector=tag,mode=smode,repeat_index=repeat_index,
                cuda_uuid=cuda_uuid,published_state_count=published)
        end
        _strip_transient!(row)
        repeat_identity=merge(Dict("sector"=>tag,"mode"=>smode,"repeat_index"=>repeat_index,"backend_id"=>full_n6_backend_id,
            "namespace"=>full_n6_namespace,"contract_sha256"=>FULL_N6_CONTRACT_SHA256,
            "phase1_o5_contract_sha256"=>PHASE1_O5_CONTRACT_SHA256),process_identity)
        component=Dict("schema_version"=>"phase1b-full-n6-repeat-child-v1","status"=>"computed_unvalidated",
            "batch"=>"N6_$(tag)_full_n6_repeat","sector"=>tag,"mode"=>smode,"repeat_index"=>repeat_index,
            "backend_id"=>full_n6_backend_id,"namespace"=>full_n6_namespace,"environment"=>environment,
            "input_identity"=>identity,"memory_preflight"=>memory,"row"=>row,"repeat_identity"=>repeat_identity,
            "published_evidence"=>evidence,"failures"=>failures)
        stage="component_validation"
        validate_full_n6_child!(component); C.write_json(joinpath(output_dir,"phase1b_full_n6_repeat_child.json"),component)
    catch err
        push!(failures,"stage=$stage: "*sprint(showerror,err,catch_backtrace())); row===nothing || _strip_transient!(row); process_identity["ended_utc"]=C.utc_now()
        for leaf in values(FULL_N6_EVIDENCE_LEAVES)
            path=joinpath(output_dir,leaf)
            isfile(path) && rm(path;force=true)
        end
        repeat_identity=merge(Dict("sector"=>tag,"mode"=>string(mode),"repeat_index"=>repeat_index,"backend_id"=>full_n6_backend_id,
            "namespace"=>full_n6_namespace,"contract_sha256"=>isfile(full_n6_contract_path()) ? C.sha256_file(full_n6_contract_path()) : repeat("0",64),
            "phase1_o5_contract_sha256"=>PHASE1_O5_CONTRACT_SHA256),process_identity)
        component=Dict("schema_version"=>"phase1b-full-n6-repeat-child-v1","status"=>"failed","batch"=>"N6_$(tag)_full_n6_repeat",
            "sector"=>tag,"mode"=>string(mode),"repeat_index"=>repeat_index,"backend_id"=>full_n6_backend_id,
            "namespace"=>full_n6_namespace,"environment"=>Dict{String,Any}(),"input_identity"=>Dict{String,Any}(),"memory_preflight"=>Dict{String,Any}(),
            "row"=>nothing,"repeat_identity"=>repeat_identity,"published_evidence"=>Dict{String,Any}(),"failures"=>failures)
        validate_full_n6_child!(component); C.write_json(joinpath(output_dir,"phase1b_full_n6_repeat_child.json"),component)
    end
    isempty(failures) || error("full-N6 child failed")
end

end # module
