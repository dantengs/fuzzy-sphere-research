module O5Phase1bBlockLanczos

"""Project-owned, fail-closed BlockLanczos adapter for the N=6 O(5) 00p pilot.

This deliberately calls public KrylovKit APIs rather than FuzzifiED's scalar
CUDA wrapper.  It has no cache I/O and is not a replacement for that wrapper.
"""

using LinearAlgebra
using Random
using SHA
using SparseArrays
using CUDA
using KrylovKit
using FuzzifiED

include(joinpath(@__DIR__, "O5Phase1Common.jl"))
using .O5Phase1Common

export run_pilot, require_phase1b_contract, block_initialization,
       solve_blocklanczos, phase1b_backend_id, phase1b_namespace,
       run_p8_repeat_child, read_published_evidence, write_published_evidence,
       validate_phase1b_component!, require_phase1b_repeat_contract,
       read_oversolve_values, write_oversolve_values, validate_repeat_identities!, phase1b_repeat_namespace,
       parse_phase1b_json, validate_phase1b_repeat_child!, validate_phase1b_repeat_child_receipt!, validate_phase1b_repeat_aggregate!

const phase1b_backend_id = "fuzzified-1.3.0-cuda-cusparse-krylovkit-blocklanczos-adapter-fp64-v1"
const phase1b_namespace = "phase1b/o5-vector-highest-weight-v1/blocklanczos-cusparse-fp64-v1"
const phase1b_repeat_namespace = phase1b_namespace * "/repeats-v1"
const CONTRACT_RELATIVE_PATH = joinpath("docs", "ai", "phase1b-blocklanczos-contract.json")
const REPEAT_CONTRACT_RELATIVE_PATH = joinpath("docs", "ai", "phase1b-p8-repeat-contract.json")
const SOLVE_STATES = 56
const COMPARISON_STATES = 48
const KRYLOV_DIM = 112
const EIG_TOL = 1e-8
const QR_TOL = 1e-12
const RAW_H_RESIDUAL_TOL = 1e-6
const RAW_GRAM_TOL = 1e-10
const PUBLISHED_MAGIC = UInt8[0x4f, 0x35, 0x50, 0x38, 0x45, 0x56, 0x32, 0x00] # O5P8EV2
const OVERSOLVE_MAGIC = UInt8[0x4f, 0x35, 0x50, 0x38, 0x4f, 0x53, 0x32, 0x00] # O5P8OS2

contract_path() = normpath(joinpath(@__DIR__, "..", CONTRACT_RELATIVE_PATH))
repeat_contract_path() = normpath(joinpath(@__DIR__, "..", REPEAT_CONTRACT_RELATIVE_PATH))
phase1b_output_dir() = get(ENV, "PHASE1B_OUTPUT", joinpath(@__DIR__, "..", "results", "adhoc-phase1b"))

# A deliberately small, dependency-free JSON reader.  Phase 1b evidence is a
# security boundary: parsing text with regular expressions lets duplicate keys,
# reordered objects, and escaped values evade validation.  It accepts strict
# UTF-8 JSON except surrogate escapes (the contracts are ASCII), and rejects
# duplicate object keys/trailing input.
mutable struct _JSONCursor
    s::String
    i::Int
end
_jsonerr(c, msg) = error("invalid JSON at byte $(c.i): $msg")
function _jskip!(c)
    while c.i <= ncodeunits(c.s) && codeunit(c.s,c.i) in (0x20,0x09,0x0a,0x0d); c.i += 1 end
end
function _jstring!(c)
    c.i <= ncodeunits(c.s) && codeunit(c.s,c.i)==0x22 || _jsonerr(c,"expected string")
    c.i += 1; out=IOBuffer()
    while c.i <= ncodeunits(c.s)
        b=codeunit(c.s,c.i); c.i += 1
        b==0x22 && return String(take!(out))
        b < 0x20 && _jsonerr(c,"control character in string")
        if b != 0x5c; write(out,b); continue end
        c.i <= ncodeunits(c.s) || _jsonerr(c,"truncated escape"); e=codeunit(c.s,c.i); c.i += 1
        if e==0x22; write(out,UInt8(0x22)) elseif e==0x5c; write(out,UInt8(0x5c)) elseif e==0x2f; write(out,UInt8(0x2f))
        elseif e==0x62; write(out,UInt8(0x08)) elseif e==0x66; write(out,UInt8(0x0c)) elseif e==0x6e; write(out,UInt8(0x0a))
        elseif e==0x72; write(out,UInt8(0x0d)) elseif e==0x74; write(out,UInt8(0x09))
        elseif e==0x75
            c.i+3 <= ncodeunits(c.s) || _jsonerr(c,"truncated unicode escape")
            h=String([Char(codeunit(c.s,k)) for k in c.i:c.i+3]); all(isxdigit,h) || _jsonerr(c,"bad unicode escape"); c.i += 4
            cp=parse(UInt32,h;base=16); (0xd800 <= cp <= 0xdfff) && _jsonerr(c,"surrogate escapes prohibited")
            write(out,Char(cp))
        else; _jsonerr(c,"invalid escape") end
    end
    _jsonerr(c,"unterminated string")
end
function _jvalue!(c)
    _jskip!(c); c.i<=ncodeunits(c.s) || _jsonerr(c,"missing value"); b=codeunit(c.s,c.i)
    if b==0x22; return _jstring!(c) end
    if b==0x7b
        c.i+=1; d=Dict{String,Any}(); _jskip!(c); if c.i<=ncodeunits(c.s) && codeunit(c.s,c.i)==0x7d; c.i+=1; return d end
        while true
            _jskip!(c); k=_jstring!(c); haskey(d,k) && _jsonerr(c,"duplicate key $k"); _jskip!(c)
            c.i<=ncodeunits(c.s) && codeunit(c.s,c.i)==0x3a || _jsonerr(c,"expected colon"); c.i+=1; d[k]=_jvalue!(c); _jskip!(c)
            c.i<=ncodeunits(c.s) || _jsonerr(c,"unterminated object"); q=codeunit(c.s,c.i); c.i+=1
            q==0x7d && return d; q==0x2c || _jsonerr(c,"expected comma or object end")
        end
    elseif b==0x5b
        c.i+=1; a=Any[]; _jskip!(c); if c.i<=ncodeunits(c.s) && codeunit(c.s,c.i)==0x5d; c.i+=1; return a end
        while true
            push!(a,_jvalue!(c)); _jskip!(c); c.i<=ncodeunits(c.s) || _jsonerr(c,"unterminated array"); q=codeunit(c.s,c.i); c.i+=1
            q==0x5d && return a; q==0x2c || _jsonerr(c,"expected comma or array end")
        end
    end
    tail=c.s[c.i:end]
    for (word,value) in (("true",true),("false",false),("null",nothing))
        startswith(tail,word) && (c.i+=ncodeunits(word); return value)
    end
    m=match(r"^-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?",tail); m===nothing && _jsonerr(c,"invalid value")
    token=m.match; c.i+=ncodeunits(token); x=try parse(Float64,token) catch; _jsonerr(c,"invalid number") end
    isfinite(x) || _jsonerr(c,"nonfinite number"); occursin(r"[.eE]",token) ? x : parse(Int,token)
end
function parse_phase1b_json(text::String)
    c=_JSONCursor(text,1); v=_jvalue!(c); _jskip!(c); c.i>ncodeunits(text) || _jsonerr(c,"trailing input"); v
end
_json_object(path::AbstractString) = begin v=parse_phase1b_json(read(path,String)); v isa AbstractDict || error("JSON root must be an object: $path"); v end
_sha256(s) = s isa AbstractString && occursin(r"^[0-9a-f]{64}$",s)
_positive_integer(x) = x isa Integer && !(x isa Bool) && x > 0
_exact_keys(d::AbstractDict, required, label) = begin Set(String.(keys(d))) == Set(required) || error("$label keys do not exactly match contract"); d end
function _strict_json_equal(a, b)
    if a isa AbstractDict && b isa AbstractDict
        Set(keys(a)) == Set(keys(b)) || return false
        return all(_strict_json_equal(a[k], b[k]) for k in keys(a))
    elseif a isa AbstractVector && b isa AbstractVector
        length(a) == length(b) || return false
        return all(_strict_json_equal(a[i], b[i]) for i in eachindex(a))
    end
    return typeof(a) === typeof(b) && isequal(a, b)
end
_expect(d,k,v,label) = (haskey(d,k) && _strict_json_equal(d[k],v)) || error("$label field $k mismatch")

function require_phase1b_contract(; path=contract_path(), expected_sha256=get(ENV, "PHASE1B_CONTRACT_SHA256", ""))
    isfile(path) || error("Phase 1b contract is missing: $path")
    digest = sha256_file(path)
    isempty(expected_sha256) || digest == lowercase(expected_sha256) ||
        error("Phase 1b contract SHA-256 mismatch: expected $expected_sha256, got $digest")
    text = read(path, String)
    occursin("\"backend_id\": \"$(phase1b_backend_id)\"", text) || error("unexpected Phase 1b backend identity")
    occursin("\"dimension\": 4450", text) && occursin("\"matrix_nnz\": 199928", text) ||
        error("Phase 1b contract lacks frozen N=6 00p matrix identity")
    return digest
end

function require_phase1b_repeat_contract(; path=repeat_contract_path(), expected_sha256=get(ENV,"PHASE1B_REPEAT_CONTRACT_SHA256",""))
    isfile(path) || error("Phase 1b p=8 repeat contract is missing: $path")
    digest=sha256_file(path); isempty(expected_sha256) || digest==lowercase(expected_sha256) || error("repeat contract SHA mismatch")
    d=_json_object(path)
    _exact_keys(d,("schema_version","scope_id","phase","sector","backend_id","namespace","block_size","modes","independent_process_repeats_per_mode","solver","gates","immutable_hashes","evidence"),"repeat contract")
    for (k,v) in (("schema_version","phase1b-p8-repeat-contract-v1"),("scope_id","o5-vector-highest-weight-v1"),("phase","p8-clean-repeat-candidate"),("backend_id",phase1b_backend_id),("namespace",phase1b_repeat_namespace),("block_size",8),("independent_process_repeats_per_mode",3)); _expect(d,k,v,"repeat contract") end
    _strict_json_equal(d["modes"], Any["analytic","default_like"]) || error("repeat contract modes mismatch")
    sector=d["sector"]; sector isa AbstractDict || error("repeat contract sector malformed"); _exact_keys(sector,("N","tag","dimension","matrix_nnz"),"repeat contract sector")
    _strict_json_equal(sector, Dict("N"=>6,"tag"=>"00p","dimension"=>4450,"matrix_nnz"=>199928)) || error("repeat contract sector mismatch")
    solver=d["solver"]; solver isa AbstractDict || error("repeat solver malformed"); _exact_keys(solver,("solve_states","comparison_state_limit","which","tol","qr_tol","krylovdim","maxiter","orthogonalizer","eager","verbosity"),"repeat solver")
    expected_solver=Dict("solve_states"=>56,"comparison_state_limit"=>48,"which"=>":SR","tol"=>1e-8,"qr_tol"=>1e-12,"krylovdim"=>112,"maxiter"=>100,"orthogonalizer"=>"ModifiedGramSchmidt2","eager"=>false,"verbosity"=>0)
    _strict_json_equal(solver, expected_solver) || error("repeat solver mismatch")
    gates=d["gates"]; gates isa AbstractDict || error("repeat gates malformed"); _exact_keys(gates,("raw_h_residual","raw_gram","refined_gram","gpu_residual_floor","eigenvalue_relative_error","labelled_projector_sine","repeat_eigenvalue_spread","repeat_labelled_projector_sine","memory_gib"),"repeat gates")
    _strict_json_equal(gates, Dict("raw_h_residual"=>1e-6,"raw_gram"=>1e-10,"refined_gram"=>1e-10,"gpu_residual_floor"=>1e-8,"eigenvalue_relative_error"=>1e-8,"labelled_projector_sine"=>1e-6,"repeat_eigenvalue_spread"=>1e-10,"repeat_labelled_projector_sine"=>1e-7,"memory_gib"=>7.2)) || error("repeat gates mismatch")
    evidence=d["evidence"]; evidence isa AbstractDict || error("repeat evidence policy malformed"); _exact_keys(evidence,("binary_format","serialization","cache_io","clean_committed_head_required"),"repeat evidence policy")
    _strict_json_equal(evidence, Dict("binary_format"=>"O5P8EV2","serialization"=>"prohibited","cache_io"=>"prohibited","clean_committed_head_required"=>true)) || error("repeat evidence policy mismatch")
    # These are intentionally asserted against the loaded immutable sources,
    # rather than merely recorded by a receipt after the fact.
    hashes = _source_hashes()
    required = Dict("fuzzified_cuda_extension"=>"e758deab83a3d161a14a2c4d1905635b5d26e8411f324678c2ddaac11a0483e8", "krylovkit_eigsolve_dispatch"=>"1a9c7c5f7878dbb608072507aa939b696c2505281acf43a6f028d61ed5420142",
        "krylovkit_block_eigensolver"=>"1b4e034b1d33fe25906e28d853794a31099af0c2218dd732ac22319b42cd6a31", "krylovkit_block_factorization"=>"221eaac2ade33446befc1e36a76244f42e338ed1cd7fef45f1c846df6935b90c",
        "krylovkit_algorithms_defaults"=>"58fb4eb6f2e53aece9198337f1e87980a7af6e75584d1193500ac45b529f729a", "project"=>"f43fdd7fd660fde435aca7c2e0b72e706eecf6bb7ca6afede44618ca527dcd68", "manifest"=>"a19b97636b1a4fc437668a185938279c230c6d3a880a62f0ffaaeb4b5bc3b819",
        "local_preferences"=>"4ac3221a7e12920ffadf9346e0fea07f0db3ed60501fd895d99542fed49911dc")
    immutable=d["immutable_hashes"]; immutable isa AbstractDict || error("repeat immutable hashes malformed")
    expected_immutable_keys=Set(["fuzzified_cuda_extension","krylovkit_eigsolve_dispatch","krylovkit_block_eigensolver","krylovkit_block_factorization","krylovkit_algorithms_defaults","Project.toml","Manifest.toml","LocalPreferences.toml"])
    Set(String.(keys(immutable)))==expected_immutable_keys || error("repeat immutable hash keys mismatch")
    for (name, expected) in required
        haskey(hashes,name) || error("repeat immutable source missing: $name")
        hashes[name]["sha256"] == expected || error("repeat immutable source hash mismatch: $name")
        get(immutable, name == "project" ? "Project.toml" : name == "manifest" ? "Manifest.toml" : name == "local_preferences" ? "LocalPreferences.toml" : name, nothing) == expected || error("repeat contract immutable source mismatch: $name")
    end
    return digest
end

_matrix_sha256(X::AbstractMatrix{Float64}) = bytes2hex(sha256(reinterpret(UInt8, vec(Matrix{Float64}(X)))))
_seed_sha256(seed) = bytes2hex(sha256(codeunits(string(seed))))

"""QR-normalize a host block with a deterministic sign convention."""
function _canonical_qr(raw::AbstractMatrix{<:Real})
    X = Matrix{Float64}(raw)
    all(isfinite, X) || error("initial block has nonfinite values")
    p = size(X, 2); p >= 1 || error("initial block must be nonempty")
    singular = svdvals(X); maximum(singular) > 0 || error("zero initial block")
    rank_tol = max(size(X)...) * eps(Float64) * maximum(singular)
    rank = count(>(rank_tol), singular)
    rank == p || error("initial block is rank deficient: rank=$rank, expected=$p")
    Q = Matrix(qr(X).Q)[:, 1:p]
    for j in 1:p
        pivot = argmax(abs.(view(Q, :, j)))
        Q[pivot, j] < 0 && (Q[:, j] .*= -1)
    end
    norm(Q' * Q - I, 2) <= 1e-12 || error("post-QR initial block is not orthonormal")
    return Q, Dict("raw_payload_sha256" => _matrix_sha256(X),
        "post_qr_payload_sha256" => _matrix_sha256(Q), "rank" => rank,
        "rank_tolerance" => rank_tol, "minimum_singular" => minimum(singular),
        "post_qr_gram_operator_norm" => norm(Q' * Q - I, 2))
end

"""Create a deterministic analytic or CUDA-random initial block on host, then QR."""
function block_initialization(dim::Integer, p::Integer, mode::Symbol; seed::Integer)
    dim > p > 0 || error("invalid block dimensions dim=$dim, p=$p")
    raw = if mode === :analytic
        # Vary frequency and quadratic phase by column.  Unlike a separable
        # sin/cos ansatz this remains full rank for the required p=8 block.
        [sin((0.37 + 0.013 * j) * i) + cos((0.11 + 0.017 * j) * i) +
         sin(0.00031 * i * i * (j + 1))
         for i in 1:dim, j in 1:p]
    elseif mode === :cpu_random
        rng = MersenneTwister(seed)
        randn(rng, Float64, dim, p)
    elseif mode === :cuda_random
        CUDA.seed!(seed)
        # Exactly p public CUDA.rand calls define the default-like raw block.
        columns = [CUDA.rand(Float64, dim) for _ in 1:p]
        CUDA.synchronize()
        hcat(Array.(columns)...)
    else
        error("unknown initialization mode: $mode")
    end
    Q, report = _canonical_qr(raw)
    report["mode"] = string(mode)
    report["seed"] = string(seed)
    report["seed_sha256"] = _seed_sha256(seed)
    return Q, report
end

function _algorithm(; krylovdim::Integer=KRYLOV_DIM, maxiter::Integer=100,
    tol::Real=EIG_TOL, qr_tol::Real=QR_TOL)
    krylovdim > 0 && maxiter > 0 || error("invalid BlockLanczos iteration dimensions")
    isfinite(tol) && tol > 0 && isfinite(qr_tol) && qr_tol > 0 || error("invalid BlockLanczos tolerance")
    KrylovKit.BlockLanczos(krylovdim=Int(krylovdim), maxiter=Int(maxiter), tol=Float64(tol),
        qr_tol=Float64(qr_tol), orth=KrylovKit.ModifiedGramSchmidt2(), eager=false, verbosity=0)
end

function _info_dict(info)
    normres = try Float64.(collect(info.normres)) catch
        error("BlockLanczos ConvergenceInfo.normres is not a finite iterable")
    end
    all(isfinite, normres) || error("BlockLanczos ConvergenceInfo has nonfinite normres")
    Dict("converged" => Int(info.converged), "normres" => normres,
        "numiter" => Int(info.numiter), "numops" => Int(info.numops))
end

function _canonical_eigensystem(values, vectors)
    vals = Float64.(real.(values))
    X = hcat((Vector{Float64}(v) for v in vectors)...)
    finite_eigensystem!(vals, X)
    order = sortperm(vals)
    return vals[order], X[:, order]
end

function _raw_residuals(A::SparseMatrixCSC{Float64,Int64}, vals, X)
    [norm(A * Vector(view(X, :, i)) - vals[i] * Vector(view(X, :, i))) /
     max(norm(A * Vector(view(X, :, i))), abs(vals[i]), 1.0) for i in eachindex(vals)]
end

"""Run public BlockLanczos, retaining all return and convergence evidence."""
function solve_blocklanczos(A::SparseMatrixCSC{Float64,Int64}, qhost::Matrix{Float64}; device::Bool,
    solve_states::Integer=SOLVE_STATES, krylovdim::Integer=KRYLOV_DIM,
    maxiter::Integer=100, tol::Real=EIG_TOL, qr_tol::Real=QR_TOL)
    size(A, 1) == size(A, 2) == size(qhost, 1) || error("matrix/initial-block dimension mismatch")
    issymmetric(A) || error("BlockLanczos requires an exactly symmetric assembled CPU sparse matrix")
    1 <= solve_states < size(A,1) || error("invalid requested BlockLanczos state count")
    krylovdim >= solve_states || error("BlockLanczos krylovdim must cover requested states")
    x0 = if device
        CUDA.allowscalar(false)
        KrylovKit.Block([CUDA.CuArray(Vector(view(qhost, :, j))) for j in axes(qhost, 2)])
    else
        KrylovKit.Block([Vector(view(qhost, :, j)) for j in axes(qhost, 2)])
    end
    operator = if device
        G = CUDA.CUSPARSE.CuSparseMatrixCSC(A)
        x -> G * x
    else
        x -> A * x
    end
    started = time_ns()
    # KrylovKit 0.10.4's explicit BlockLanczos overload has no `issymmetric`
    # keyword.  The algorithm selection and exact `issymmetric(A)` assertion
    # above are the only supported symmetric-operator declaration.
    values, vectors, info = KrylovKit.eigsolve(operator, x0, Int(solve_states), :SR,
        _algorithm(; krylovdim, maxiter, tol, qr_tol))
    device && CUDA.synchronize()
    eigensolve_seconds = (time_ns() - started) / 1e9
    vals, X = _canonical_eigensystem(values, device ? Array.(vectors) : vectors)
    idata = _info_dict(info)
    length(vals) >= solve_states || error("BlockLanczos returned fewer than $solve_states states")
    idata["converged"] >= solve_states || error("BlockLanczos converged only $(idata["converged"])/$solve_states states")
    length(idata["normres"]) >= solve_states || error("BlockLanczos omitted residual estimates for requested states")
    rawres = _raw_residuals(A, vals, X)
    maximum(rawres) <= RAW_H_RESIDUAL_TOL || error("raw H residual exceeds $RAW_H_RESIDUAL_TOL")
    rawgram = norm(X' * X - I, 2)
    rawgram <= RAW_GRAM_TOL || error("raw full-returned Gram exceeds $RAW_GRAM_TOL")
    return (values=vals, vectors=X, report=Dict("actual_returned_states" => length(vals),
        "convergence_info" => idata, "raw_payload_sha256" => payload_sha256(vals, X),
        "raw_max_h_residual" => maximum(rawres), "raw_h_residuals" => rawres,
        "raw_gram_operator_norm" => rawgram, "raw_gram_limit" => RAW_GRAM_TOL, "eigensolve_seconds" => eigensolve_seconds,
        "operator_symmetric_exact" => true, "issymmetric_api_keyword_unsupported" => true))
end

function _prepare_for_comparison(model, solved; comparison_state_limit::Integer=COMPARISON_STATES)
    prefix = complete_prefix(solved.values, comparison_state_limit)
    vals = copy(solved.values[prefix.indices]); X = copy(solved.vectors[:, prefix.indices])
    levels, refinement = refine_eigensystem!(vals, X, model.hmat, model.l2mat, model.c2mat)
    return (values=vals, vectors=X, levels=levels, refinement=refinement, cutoff=Dict(
        "comparison_state_limit" => prefix.comparison_state_limit,
        "validated_state_count" => prefix.validated_state_count,
        "cutoff_action" => prefix.cutoff_action,
        "excluded_cutoff_cluster" => prefix.excluded_cutoff_cluster,
        "energy_cluster_tolerance" => prefix.energy_cluster_tolerance),
        published_prefix_payload_sha256=payload_sha256(vals, X))
end

function _source_hashes()
    root = normpath(joinpath(@__DIR__, ".."))
    extension = Base.get_extension(FuzzifiED, :FuzzifiEDCUDAExt)
    extension === nothing && error("FuzzifiEDCUDAExt is not loaded")
    sources = Dict("adapter" => @__FILE__, "phase1_common" => joinpath(@__DIR__, "O5Phase1Common.jl"),
        "phase0_common" => joinpath(@__DIR__, "Phase0Common.jl"), "safe_fuzzified_cpu" => joinpath(@__DIR__, "SafeFuzzifiedCPU.jl"),
        "phase1_contract" => joinpath(root, "docs", "ai", "phase1-o5-contract.json"),
        "phase1b_contract" => contract_path(), "phase1b_repeat_contract" => repeat_contract_path(),
        "project" => joinpath(root, "Project.toml"), "manifest" => joinpath(root, "Manifest.toml"),
        "local_preferences" => joinpath(root, "LocalPreferences.toml"), "fuzzified_cuda_extension" => pathof(extension),
        "krylovkit_algorithms_defaults" => joinpath(dirname(pathof(KrylovKit)), "algorithms.jl"),
        "krylovkit_eigsolve_dispatch" => joinpath(dirname(pathof(KrylovKit)), "eigsolve", "eigsolve.jl"),
        "krylovkit_block_eigensolver" => joinpath(dirname(pathof(KrylovKit)), "eigsolve", "blocklanczos.jl"),
        "krylovkit_block_factorization" => joinpath(dirname(pathof(KrylovKit)), "factorizations", "blocklanczos.jl"))
    Dict(key => Dict("path" => path, "sha256" => sha256_file(path)) for (key, path) in sources if isfile(path))
end

function _independent_models()
    cpu, gpu = build_o5_sector(6, first(COARSE_SECTORS)), build_o5_sector(6, first(COARSE_SECTORS))
    cb, gb = active_basis_fingerprint(cpu.basis), active_basis_fingerprint(gpu.basis)
    cb.full_active_sha256 == gb.full_active_sha256 || error("full active basis fingerprints differ")
    active_basis_exact_equal(cpu.basis, gpu.basis) || error("independently rebuilt active basis arrays differ")
    A, B = SparseMatrixCSC(cpu.hmat), SparseMatrixCSC(gpu.hmat)
    size(A, 1) == 4450 && nnz(A) == 199928 || error("frozen N=6 00p matrix dimensions do not match contract")
    A == B || error("independently rebuilt N=6 00p Hamiltonians differ")
    terms_sha256(cpu.hterms) == terms_sha256(gpu.hterms) || error("independent Hamiltonian term hashes differ")
    return cpu, gpu, A, Dict("active_basis_structure_sha256" => cb.structure_sha256,
        "active_basis_full_sha256" => cb.full_active_sha256, "hamiltonian_terms_sha256" => terms_sha256(cpu.hterms),
        "hamiltonian_matrix_sha256" => sparse_matrix_sha256(A), "dimension" => size(A, 1), "nnz" => nnz(A))
end

function _artifact_identity(A, p, mode, init, solved, prepared; device::Bool, repeat_index::Int, namespace::String=phase1b_namespace)
    device_descriptor = device ? Dict("ordinal" => CUDA.deviceid(CUDA.device()), "name" => string(CUDA.name(CUDA.device())),
        "runtime_version" => string(CUDA.runtime_version()), "cuda_uuid" => lowercase(string(CUDA.uuid(CUDA.device())))) : Dict("kind" => "cpu")
    algorithm_descriptor = Dict("algorithm" => "BlockLanczos", "which" => ":SR", "symmetric_operator" => true,
        "symmetry_assertion_sha256" => bytes2hex(sha256(codeunits("issymmetric(A)==true;explicit BlockLanczos;no issymmetric keyword"))),
        "krylovdim" => KRYLOV_DIM, "maxiter" => 100, "tol" => EIG_TOL, "qr_tol" => QR_TOL,
        "orthogonalizer" => "ModifiedGramSchmidt2", "eager" => false, "verbosity" => 0)
    Dict("backend_id" => phase1b_backend_id, "namespace" => namespace,
        "algorithm" => algorithm_descriptor, "block_size" => p, "block_rank" => init["rank"],
        "mode" => string(mode), "repeat_index" => repeat_index, "seed" => init["seed"], "seed_sha256" => init["seed_sha256"],
        "seed_role" => (mode === :analytic ? "process_identity_only" : "cuda_sequential_random_seed"),
        "initialization_algorithm" => (mode === :analytic ? "analytic_formula_v2" : "CUDA.seed!;p sequential CUDA.rand;host_qr_signfix"),
        "initial_raw_sha256" => init["raw_payload_sha256"], "initial_post_qr_sha256" => init["post_qr_payload_sha256"],
        "convergence" => Dict("returned" => solved.report["actual_returned_states"], "converged" => solved.report["convergence_info"]["converged"],
            "numiter" => solved.report["convergence_info"]["numiter"], "numops" => solved.report["convergence_info"]["numops"],
            "max_normres" => maximum(solved.report["convergence_info"]["normres"])),
        "requested_states" => SOLVE_STATES, "comparison_state_limit" => COMPARISON_STATES,
        "published_states" => prepared.cutoff["validated_state_count"], "raw_payload_sha256" => solved.report["raw_payload_sha256"],
        "published_payload_sha256" => prepared.published_prefix_payload_sha256, "matrix_sha256" => sparse_matrix_sha256(A),
        "device" => device_descriptor, "cache_io" => "prohibited")
end

function _failed_artifact_identity(p, mode, repeat_index, failure; namespace::String=phase1b_namespace)
    Dict("backend_id" => phase1b_backend_id, "namespace" => namespace, "block_size" => p,
        "mode" => string(mode), "repeat_index" => repeat_index, "status" => "failed-before-artifact",
        "failure_sha256" => bytes2hex(sha256(codeunits(failure))), "cache_io" => "prohibited")
end

function _run_case(cpu, A, p::Int, mode::Symbol; repeat_index::Int=1, namespace::String=phase1b_namespace)
    repeat_index >= 1 || error("repeat index must be positive")
    cpu_seed = 0x1b600000 + 10000 * repeat_index + 100 * p + (mode === :analytic ? 1 : 2)
    gpu_seed = 0x1b700000 + 10000 * repeat_index + 100 * p + (mode === :analytic ? 1 : 2)
    c_mode = mode === :analytic ? :analytic : :cpu_random
    g_mode = mode === :analytic ? :analytic : :cuda_random
    cblock, cinit = block_initialization(size(A, 1), p, c_mode; seed=cpu_seed)
    gblock, ginit = block_initialization(size(A, 1), p, g_mode; seed=gpu_seed)
    cpu_solved = solve_blocklanczos(A, cblock; device=false)
    gpu_solved = solve_blocklanczos(A, gblock; device=true)
    cpu_prepared, gpu_prepared = _prepare_for_comparison(cpu, cpu_solved), _prepare_for_comparison(cpu, gpu_solved)
    cpu_prepared.cutoff["validated_state_count"] == gpu_prepared.cutoff["validated_state_count"] ||
        error("CPU/GPU complete-prefix state count mismatch")
    gpu_limit = max(10 * cpu_prepared.refinement["max_h_residual"], 1e-8)
    gpu_prepared.refinement["max_h_residual"] <= gpu_limit || error("GPU refined H residual exceeds applied threshold")
    eigen_error = O5Phase1Common.Phase0Common.eigenvalue_error(cpu_prepared.values, gpu_prepared.values)
    eigen_error <= 1e-8 || error("CPU/GPU relative eigenvalue error exceeds threshold")
    projectors = labelled_projector_comparison(cpu_prepared.levels, gpu_prepared.levels)
    return Dict("block_size" => p, "mode" => string(mode), "status" => "computed_unvalidated",
        "cpu_initialization" => cinit, "gpu_initialization" => ginit,
        "cpu" => merge(cpu_solved.report, Dict("refinement" => cpu_prepared.refinement, "cutoff" => cpu_prepared.cutoff,
            "published_prefix_payload_sha256" => cpu_prepared.published_prefix_payload_sha256)),
        "gpu" => merge(gpu_solved.report, Dict("refinement" => gpu_prepared.refinement, "cutoff" => gpu_prepared.cutoff,
            "published_prefix_payload_sha256" => gpu_prepared.published_prefix_payload_sha256,
            "applied_gpu_residual_limit" => gpu_limit, "actual_eigenvalue_relative_error" => eigen_error)),
        "cpu_gpu_labelled_projector_comparison" => projectors,
        "artifact_identity" => Dict("cpu" => _artifact_identity(A,p,mode,cinit,cpu_solved,cpu_prepared;device=false,repeat_index=repeat_index,namespace=namespace),
            "gpu" => _artifact_identity(A,p,mode,ginit,gpu_solved,gpu_prepared;device=true,repeat_index=repeat_index,namespace=namespace)),
        "cache_policy" => "no cache reads or writes; receipt-only fail-closed evidence",
        "_cpu_levels" => cpu_prepared.levels, "_gpu_levels" => gpu_prepared.levels,
        "_cpu_values" => cpu_prepared.values, "_cpu_vectors" => cpu_prepared.vectors,
        "_gpu_values" => gpu_prepared.values, "_gpu_vectors" => gpu_prepared.vectors,
        "_cpu_oversolve_values" => copy(cpu_solved.values), "_gpu_oversolve_values" => copy(gpu_solved.values),
        "_cpu_raw_values" => copy(cpu_solved.values), "_cpu_raw_vectors" => copy(cpu_solved.vectors),
        "_gpu_raw_values" => copy(gpu_solved.values), "_gpu_raw_vectors" => copy(gpu_solved.vectors))
end

function _negative_control_gate(errtext::AbstractString)
    if occursin("labelled-block projector", errtext) || occursin("labelled-block principal", errtext)
        return "complete_labelled_projector"
    elseif occursin("unmatched/ambiguous whole L2/C2 labelled block", errtext)
        return "complete_labelled_block_matching"
    end
    return nothing
end

function _cross_block_sensitivity(cases, mode)
    four = cases[(4, mode)]; eight = cases[(8, mode)]
    c4, c8 = four["_cpu_levels"], eight["_cpu_levels"]
    g4, g8 = four["_gpu_levels"], eight["_gpu_levels"]
    # Prepared levels are retained transiently only to form projector evidence;
    # receipts store projector metrics, not mutable cache payloads.
    return Dict("cpu" => labelled_projector_comparison(c4, c8),
        "gpu" => labelled_projector_comparison(g4, g8))
end

function _strip_transient!(case)
    for key in ("_cpu_levels", "_gpu_levels", "_cpu_values", "_cpu_vectors", "_gpu_values", "_gpu_vectors", "_cpu_oversolve_values", "_gpu_oversolve_values", "_cpu_raw_values", "_cpu_raw_vectors", "_gpu_raw_values", "_gpu_raw_vectors")
        pop!(case, key, nothing)
    end
    return case
end

function _binary_identity(; role, mode, repeat_index, contract_sha256=require_phase1b_repeat_contract(), matrix_sha256="")
    role in ("cpu","gpu") || error("binary role must be cpu or gpu"); mode in ("analytic","default_like") || error("binary mode mismatch")
    repeat_index in 1:3 || error("binary repeat mismatch"); _sha256(contract_sha256) || error("binary contract hash malformed"); _sha256(matrix_sha256) || error("binary matrix hash malformed")
    Dict("role"=>role,"backend_id"=>phase1b_backend_id,"namespace"=>phase1b_repeat_namespace,"contract_sha256"=>contract_sha256,"matrix_sha256"=>matrix_sha256,"mode"=>mode,"repeat_index"=>Int(repeat_index))
end
function _identity_sha(id)
    fields = (id[k] isa Integer ? string(id[k]) : id[k] for k in ("role","backend_id","namespace","contract_sha256","matrix_sha256","mode","repeat_index"))
    return bytes2hex(sha256(codeunits(join(fields, "\0"))))
end
function _write_identity(io, id)
    for k in ("role","backend_id","namespace","contract_sha256","matrix_sha256","mode")
        b=Vector{UInt8}(codeunits(id[k])); 1 <= length(b) <= 256 || error("invalid binary identity length"); write(io,Int64(length(b))); write(io,b)
    end
    write(io,Int64(id["repeat_index"])); write(io,Vector{UInt8}(codeunits(_identity_sha(id))))
end
function _read_identity(io)
    names=("role","backend_id","namespace","contract_sha256","matrix_sha256","mode"); d=Dict{String,Any}()
    for k in names
        n=read(io,Int64); 1 <= n <= 256 || error("invalid binary identity length"); b=Vector{UInt8}(undef,Int(n)); read!(io,b)
        d[k]=try String(b) catch; error("invalid binary identity UTF-8") end
    end
    d["repeat_index"]=Int(read(io,Int64)); digestbytes=Vector{UInt8}(undef,64); read!(io,digestbytes); digest=String(digestbytes); _sha256(digest) && digest==_identity_sha(d) || error("binary identity digest mismatch")
    _binary_identity(;role=d["role"],mode=d["mode"],repeat_index=d["repeat_index"],contract_sha256=d["contract_sha256"],matrix_sha256=d["matrix_sha256"]); d["identity_sha256"]=digest; d
end
function _expect_binary_identity(id; expected_role=nothing,expected_mode=nothing,expected_repeat=nothing,expected_contract_sha256=nothing,expected_matrix_sha256=nothing)
    expected_role===nothing || id["role"]==expected_role || error("binary role mismatch"); expected_mode===nothing || id["mode"]==expected_mode || error("binary mode mismatch")
    expected_repeat===nothing || id["repeat_index"]==expected_repeat || error("binary repeat mismatch"); expected_contract_sha256===nothing || id["contract_sha256"]==expected_contract_sha256 || error("binary contract binding mismatch")
    expected_matrix_sha256===nothing || id["matrix_sha256"]==expected_matrix_sha256 || error("binary matrix binding mismatch"); id["backend_id"]==phase1b_backend_id || error("binary backend mismatch"); id["namespace"]==phase1b_repeat_namespace || error("binary namespace mismatch")
end

function write_published_evidence(path::AbstractString, values::AbstractVector{Float64}, vectors::AbstractMatrix{Float64}; mode::AbstractString, repeat_index::Integer, role::String="cpu", contract_sha256::String=require_phase1b_repeat_contract(), matrix_sha256::String=repeat("0",64))
    finite_eigensystem!(values, vectors)
    dim, count = size(vectors); dim > 0 && count == length(values) || error("invalid published evidence dimensions")
    id=_binary_identity(;role,mode,repeat_index,contract_sha256,matrix_sha256)
    digest = payload_sha256(values, vectors)
    mkpath(dirname(path))
    open(path, "w") do io
        write(io, PUBLISHED_MAGIC); write(io, Int64(2), Int64(dim), Int64(count)); _write_identity(io,id)
        write(io, Vector{UInt8}(codeunits(digest))); write(io, values); write(io, vectors)
    end
    Dict("path" => path, "byte_count" => filesize(path), "sha256" => sha256_file(path), "payload_sha256" => digest,
        "dimension" => dim, "count" => count, "mode" => mode, "repeat_index" => Int(repeat_index), "format" => "O5P8EV2", "identity"=>id)
end

function read_published_evidence(path::AbstractString; expected_mode::Union{Nothing,String}=nothing, expected_repeat::Union{Nothing,Int}=nothing, expected_role::Union{Nothing,String}=nothing, expected_contract_sha256::Union{Nothing,String}=nothing, expected_matrix_sha256::Union{Nothing,String}=nothing)
    isfile(path) || error("published evidence missing: $path")
    open(path, "r") do io
        magic=Vector{UInt8}(undef,length(PUBLISHED_MAGIC)); read!(io,magic); magic == PUBLISHED_MAGIC || error("published evidence magic mismatch")
        version, dim, count = read(io, Int64), read(io, Int64), read(io, Int64)
        version == 2 || error("unsupported published evidence version"); id=_read_identity(io)
        # Check all allocation-driving fields before allocating.  The repeat
        # route is fixed at 4450x48, and the generic reader remains bounded
        # for unit tests only.
        1 <= dim <= 100_000 && 1 <= count <= 256 && count <= dim || error("invalid published evidence header")
        payload_bytes = Int(dim) * Int(count) * sizeof(Float64) # header caps above prevent overflow
        payload_bytes <= 200 * 1024 * 1024 || error("published evidence payload exceeds safe allocation ceiling")
        digestbytes=Vector{UInt8}(undef,64); read!(io,digestbytes); mode = id["mode"]; digest = String(digestbytes)
        occursin(r"^[0-9a-f]{64}$", digest) || error("published evidence digest malformed")
        values = Vector{Float64}(undef, Int(count)); vectors = Matrix{Float64}(undef, Int(dim), Int(count))
        read!(io, values); read!(io, vectors); eof(io) || error("published evidence has trailing bytes")
        finite_eigensystem!(values, vectors); payload_sha256(values, vectors) == digest || error("published evidence payload hash mismatch")
        _expect_binary_identity(id;expected_role,expected_mode,expected_repeat,expected_contract_sha256,expected_matrix_sha256)
        Dict("values" => values, "vectors" => vectors, "mode" => mode, "repeat_index" => id["repeat_index"],
            "payload_sha256" => digest, "file_sha256" => sha256_file(path), "byte_count" => filesize(path), "path" => path, "identity"=>id,
            "dimension" => Int(dim), "count" => Int(count))
    end
end

"""Persist only the full solver energy list needed to independently re-check 48/49."""
function write_oversolve_values(path::AbstractString, values::AbstractVector{Float64}; mode::AbstractString, repeat_index::Integer, role::String="cpu", contract_sha256::String=require_phase1b_repeat_contract(), matrix_sha256::String=repeat("0",64))
    all(isfinite, values) && length(values) >= SOLVE_STATES || error("invalid oversolve energy evidence")
    id=_binary_identity(;role,mode,repeat_index,contract_sha256,matrix_sha256)
    digest=bytes2hex(sha256(reinterpret(UInt8, values))); mkpath(dirname(path))
    open(path,"w") do io
        write(io,OVERSOLVE_MAGIC); write(io,Int64(2),Int64(length(values))); _write_identity(io,id); write(io,Vector{UInt8}(codeunits(digest))); write(io,values)
    end
    Dict("path"=>path,"sha256"=>sha256_file(path),"byte_count"=>filesize(path),"payload_sha256"=>digest,"count"=>length(values),"mode"=>mode,"repeat_index"=>Int(repeat_index),"format"=>"O5P8OS2","identity"=>id)
end

function read_oversolve_values(path::AbstractString; expected_mode::String, expected_repeat::Int, expected_role::Union{Nothing,String}=nothing, expected_contract_sha256::Union{Nothing,String}=nothing, expected_matrix_sha256::Union{Nothing,String}=nothing)
    isfile(path) || error("oversolve evidence missing: $path")
    open(path,"r") do io
        magic=Vector{UInt8}(undef,length(OVERSOLVE_MAGIC)); read!(io,magic); magic==OVERSOLVE_MAGIC || error("oversolve evidence magic mismatch")
        version,count=read(io,Int64),read(io,Int64); version==2 && SOLVE_STATES <= count <= 256 || error("invalid oversolve evidence header"); id=_read_identity(io)
        values_bytes=Int(count)*sizeof(Float64); values_bytes <= 4096 || error("oversolve evidence exceeds safe allocation ceiling")
        digestbytes=Vector{UInt8}(undef,64); read!(io,digestbytes); _expect_binary_identity(id;expected_role,expected_mode,expected_repeat,expected_contract_sha256,expected_matrix_sha256)
        values=Vector{Float64}(undef,Int(count)); read!(io,values); eof(io) || error("oversolve evidence has trailing bytes")
        all(isfinite,values) || error("oversolve evidence contains nonfinite values")
        digest=String(digestbytes); occursin(r"^[0-9a-f]{64}$",digest) && bytes2hex(sha256(reinterpret(UInt8,values)))==digest || error("oversolve evidence hash mismatch")
        Dict("values"=>values,"sha256"=>sha256_file(path),"payload_sha256"=>digest,"count"=>Int(count),"path"=>path,"identity"=>id)
    end
end

"""One independent-process p=8 child.  It writes non-cache binary published evidence."""
function run_p8_repeat_child(; mode::Symbol, repeat_index::Int, output_dir::AbstractString=phase1b_output_dir())
    mode in (:analytic, :default_like) || error("repeat child mode must be analytic or default_like")
    repeat_index in 1:3 || error("repeat child index must be 1, 2, or 3")
    failures=String[]; environment=Dict{String,Any}(); identity=Dict{String,Any}(); memory=Dict{String,Any}(); row=nothing
    started_utc=utc_now(); process_identity=Dict{String,Any}("pid"=>getpid(),"started_utc"=>started_utc,"ended_utc"=>"pending","julia_process_identity"=>"julia-pid-$(getpid())","cuda_uuid"=>"unavailable")
    try
        require_phase1b_contract(); require_phase1b_repeat_contract(); require_contract(); CUDA.functional() || error("CUDA is not functional"); CUDA.allowscalar(false)
        isempty(get(ENV,"PHASE1B_ORIGINAL_WORKSPACE","")) && error("original workspace path is required for repeat evidence")
        uuid=lowercase(string(CUDA.uuid(CUDA.device()))); occursin(r"^[0-9a-f-]+$",uuid) || error("CUDA device UUID malformed")
        process_identity["cuda_uuid"]=uuid
        environment=Dict("cuda_functional"=>true,"scalar_indexing_disabled"=>true,"cuda_uuid"=>uuid,"process_identity"=>process_identity,"source_sha256"=>_source_hashes(),
            "versions"=>O5Phase1Common.Phase0Common.package_versions(["FuzzifiED","CUDA","KrylovKit"]),"project_provenance"=>provenance())
        cpu, unused, A, identity = _independent_models(); unused === nothing && error("unreachable model guard")
        projected=conservative_memory_estimate(A,SOLVE_STATES;vectors=KRYLOV_DIM+SOLVE_STATES+16)
        memory=Dict("estimate"=>projected,"gate"=>phase1_memory_gate(projected["conservative_total_bytes"];external_used_bytes=parse(Int,get(ENV,"PHASE1B_EXTERNAL_USED_BYTES","0"))))
        row=_run_case(cpu,A,8,mode;repeat_index=repeat_index,namespace=phase1b_repeat_namespace)
        matrix_sha=identity["hamiltonian_matrix_sha256"]; contract_sha=require_phase1b_repeat_contract()
        cpu_file=write_published_evidence(joinpath(output_dir,"cpu_published.o5p8"),row["_cpu_values"],row["_cpu_vectors"];mode=string(mode),repeat_index=repeat_index,role="cpu",contract_sha256=contract_sha,matrix_sha256=matrix_sha)
        gpu_file=write_published_evidence(joinpath(output_dir,"gpu_published.o5p8"),row["_gpu_values"],row["_gpu_vectors"];mode=string(mode),repeat_index=repeat_index,role="gpu",contract_sha256=contract_sha,matrix_sha256=matrix_sha)
        cpu_raw=write_published_evidence(joinpath(output_dir,"cpu_raw.o5p8"),row["_cpu_raw_values"],row["_cpu_raw_vectors"];mode=string(mode),repeat_index=repeat_index,role="cpu",contract_sha256=contract_sha,matrix_sha256=matrix_sha)
        gpu_raw=write_published_evidence(joinpath(output_dir,"gpu_raw.o5p8"),row["_gpu_raw_values"],row["_gpu_raw_vectors"];mode=string(mode),repeat_index=repeat_index,role="gpu",contract_sha256=contract_sha,matrix_sha256=matrix_sha)
        cpu_oversolve=write_oversolve_values(joinpath(output_dir,"cpu_oversolve.o5p8"),row["_cpu_oversolve_values"];mode=string(mode),repeat_index=repeat_index,role="cpu",contract_sha256=contract_sha,matrix_sha256=matrix_sha)
        gpu_oversolve=write_oversolve_values(joinpath(output_dir,"gpu_oversolve.o5p8"),row["_gpu_oversolve_values"];mode=string(mode),repeat_index=repeat_index,role="gpu",contract_sha256=contract_sha,matrix_sha256=matrix_sha)
        open(joinpath(output_dir,"repeat.meta"),"w") do io
            println(io,"mode=$(mode)"); println(io,"repeat_index=$(repeat_index)")
            println(io,"cpu_cutoff=$(row["cpu"]["cutoff"]["cutoff_action"])"); println(io,"gpu_cutoff=$(row["gpu"]["cutoff"]["cutoff_action"])")
            println(io,"cpu_published=$(row["cpu"]["cutoff"]["validated_state_count"])"); println(io,"gpu_published=$(row["gpu"]["cutoff"]["validated_state_count"])")
            println(io,"cpu_binary_sha256=$(cpu_file["sha256"])"); println(io,"gpu_binary_sha256=$(gpu_file["sha256"])")
            println(io,"cpu_raw_sha256=$(cpu_raw["sha256"])"); println(io,"gpu_raw_sha256=$(gpu_raw["sha256"])")
            println(io,"cpu_oversolve_sha256=$(cpu_oversolve["sha256"])"); println(io,"gpu_oversolve_sha256=$(gpu_oversolve["sha256"])")
        end
        _strip_transient!(row)
        process_identity["ended_utc"]=utc_now()
        component=Dict("schema_version"=>"phase1b-p8-repeat-child-v1","status"=>"computed_unvalidated","batch"=>"N6_00p_p8_repeat",
            "mode"=>string(mode),"repeat_index"=>repeat_index,"backend_id"=>phase1b_backend_id,"namespace"=>phase1b_repeat_namespace,
            "environment"=>environment,"input_identity"=>identity,"memory_preflight"=>memory,"row"=>row,
            "repeat_identity"=>merge(Dict("mode"=>string(mode),"repeat_index"=>repeat_index,"backend_id"=>phase1b_backend_id,"namespace"=>phase1b_repeat_namespace,"contract_sha256"=>contract_sha,"matrix_sha256"=>matrix_sha),process_identity),
            "published_evidence"=>Dict("cpu"=>cpu_file,"gpu"=>gpu_file,"cpu_raw"=>cpu_raw,"gpu_raw"=>gpu_raw,"cpu_oversolve"=>cpu_oversolve,"gpu_oversolve"=>gpu_oversolve),"failures"=>failures)
        validate_phase1b_repeat_child!(component)
        write_json(joinpath(output_dir,"phase1b_p8_repeat_child.json"),component)
    catch err
        push!(failures,sprint(showerror,err,catch_backtrace())); row === nothing || _strip_transient!(row)
        process_identity["ended_utc"]=utc_now()
        fallback_contract=isfile(repeat_contract_path()) ? sha256_file(repeat_contract_path()) : repeat("0",64)
        fallback_matrix=get(identity,"hamiltonian_matrix_sha256",repeat("0",64))
        component=Dict("schema_version"=>"phase1b-p8-repeat-child-v1","status"=>"failed","batch"=>"N6_00p_p8_repeat",
            "mode"=>string(mode),"repeat_index"=>repeat_index,"backend_id"=>phase1b_backend_id,"namespace"=>phase1b_repeat_namespace,
            "environment"=>environment,"input_identity"=>identity,"memory_preflight"=>memory,"row"=>row,"repeat_identity"=>merge(Dict("mode"=>string(mode),"repeat_index"=>repeat_index,"backend_id"=>phase1b_backend_id,"namespace"=>phase1b_repeat_namespace,"contract_sha256"=>fallback_contract,"matrix_sha256"=>fallback_matrix),process_identity),"published_evidence"=>Dict(),"failures"=>failures)
        validate_phase1b_repeat_child!(component)
        mkpath(output_dir); write_json(joinpath(output_dir,"phase1b_p8_repeat_child.json"),component)
    end
    isempty(failures) || error("Phase 1b p=8 repeat child failed")
end

function _read_repeat_meta(path)
    isfile(path) || error("repeat metadata missing: $path")
    data=Dict{String,String}()
    for line in eachline(path)
        pair=split(line,"=";limit=2); length(pair)==2 || error("malformed repeat metadata")
        haskey(data,pair[1]) && error("duplicate repeat metadata key"); data[pair[1]]=pair[2]
    end
    _require_keys(data,("mode","repeat_index","cpu_cutoff","gpu_cutoff","cpu_published","gpu_published","cpu_binary_sha256","gpu_binary_sha256","cpu_raw_sha256","gpu_raw_sha256","cpu_oversolve_sha256","gpu_oversolve_sha256"),"repeat metadata")
    data
end

function validate_phase1b_repeat_child!(c::AbstractDict)
    _exact_keys(c,("schema_version","status","batch","mode","repeat_index","backend_id","namespace","environment","input_identity","memory_preflight","row","repeat_identity","published_evidence","failures"),"repeat child")
    for (k,v) in (("schema_version","phase1b-p8-repeat-child-v1"),("batch","N6_00p_p8_repeat"),("backend_id",phase1b_backend_id),("namespace",phase1b_repeat_namespace)); _expect(c,k,v,"repeat child") end
    c["status"] in ("computed_unvalidated","failed") || error("repeat child status invalid"); c["mode"] in ("analytic","default_like") && typeof(c["repeat_index"])===Int && c["repeat_index"] in 1:3 || error("repeat child mode/repeat invalid")
    all(c[k] isa AbstractDict for k in ("environment","input_identity","memory_preflight","repeat_identity","published_evidence")) || error("repeat child object field malformed"); c["failures"] isa AbstractVector || error("repeat child failures malformed")
    r=c["repeat_identity"]; _exact_keys(r,("mode","repeat_index","backend_id","namespace","contract_sha256","matrix_sha256","pid","started_utc","ended_utc","julia_process_identity","cuda_uuid"),"repeat child identity")
    for k in ("mode","repeat_index","backend_id","namespace"); _expect(r,k,c[k],"repeat child identity") end
    _sha256(r["contract_sha256"]) && _sha256(r["matrix_sha256"]) && _positive_integer(r["pid"]) || error("repeat child identity binding malformed")
    all(x->x isa AbstractString && !isempty(x),(r["started_utc"],r["ended_utc"],r["julia_process_identity"],r["cuda_uuid"])) || error("repeat child process identity malformed")
    if c["status"]=="computed_unvalidated"
        isempty(c["failures"]) || error("successful repeat child has failures"); c["row"] isa AbstractDict || error("successful repeat child row missing")
        row=c["row"]; row["status"]=="computed_unvalidated" && row["block_size"]==8 && row["mode"]==c["mode"] || error("successful repeat child row mismatch")
        get(c["input_identity"],"hamiltonian_matrix_sha256",nothing)==r["matrix_sha256"] || error("repeat child matrix binding mismatch")
        env=c["environment"]; get(env,"cuda_uuid",nothing)==r["cuda_uuid"] || error("repeat child environment CUDA UUID mismatch")
        get(get(env,"process_identity",Dict()),"pid",nothing)==r["pid"] || error("repeat child environment PID mismatch")
        sources=get(env,"source_sha256",nothing); sources isa AbstractDict && !isempty(sources) || error("repeat child source manifest missing")
        all(v isa AbstractDict && _sha256(get(v,"sha256",nothing)) && get(v,"path",nothing) isa AbstractString for v in values(sources)) || error("repeat child source manifest malformed")
        for side in ("cpu","gpu")
            report=get(row,side,nothing); report isa AbstractDict || error("repeat child $side report missing")
            get(report,"raw_max_h_residual",Inf) <= RAW_H_RESIDUAL_TOL || error("repeat child $side raw H gate failed")
            get(report,"raw_gram_operator_norm",Inf) <= RAW_GRAM_TOL || error("repeat child $side raw Gram gate failed")
        end
        artifacts=get(row,"artifact_identity",nothing); artifacts isa AbstractDict || error("repeat child artifact identities missing")
        _exact_keys(artifacts,("cpu","gpu"),"repeat child artifact identities")
        for side in ("cpu","gpu")
            artifact=get(artifacts,side,nothing); artifact isa AbstractDict || error("repeat child $side artifact identity missing")
            for (key, expected) in (("backend_id",phase1b_backend_id),("namespace",phase1b_repeat_namespace),("mode",c["mode"]),("repeat_index",c["repeat_index"]),("block_size",8),("matrix_sha256",r["matrix_sha256"]),("cache_io","prohibited"))
                _expect(artifact,key,expected,"repeat child $side artifact identity")
            end
        end
        get(get(artifacts["cpu"],"device",Dict()),"kind",nothing)=="cpu" || error("repeat child CPU artifact device mismatch")
        get(get(artifacts["gpu"],"device",Dict()),"cuda_uuid",nothing)==r["cuda_uuid"] || error("repeat child GPU artifact UUID mismatch")
        _exact_keys(c["published_evidence"],("cpu","gpu","cpu_raw","gpu_raw","cpu_oversolve","gpu_oversolve"),"repeat child evidence")
        for (name,role) in (("cpu","cpu"),("gpu","gpu"),("cpu_raw","cpu"),("gpu_raw","gpu"),("cpu_oversolve","cpu"),("gpu_oversolve","gpu"))
            e=get(c["published_evidence"],name,nothing); e isa AbstractDict || error("repeat child evidence $name missing"); e["identity"] isa AbstractDict || error("repeat child evidence identity missing")
            _expect_binary_identity(e["identity"];expected_role=role,expected_mode=c["mode"],expected_repeat=c["repeat_index"],expected_contract_sha256=r["contract_sha256"],expected_matrix_sha256=r["matrix_sha256"])
            _sha256(e["sha256"]) && _sha256(e["payload_sha256"]) || error("repeat child evidence hash malformed")
        end
        row["cpu"]["raw_payload_sha256"]==c["published_evidence"]["cpu_raw"]["payload_sha256"] || error("CPU raw payload binding mismatch")
        row["gpu"]["raw_payload_sha256"]==c["published_evidence"]["gpu_raw"]["payload_sha256"] || error("GPU raw payload binding mismatch")
        artifacts["cpu"]["published_payload_sha256"]==c["published_evidence"]["cpu"]["payload_sha256"] || error("CPU published payload binding mismatch")
        artifacts["gpu"]["published_payload_sha256"]==c["published_evidence"]["gpu"]["payload_sha256"] || error("GPU published payload binding mismatch")
    else
        !isempty(c["failures"]) || error("failed repeat child lacks failure")
    end
    c
end
function validate_phase1b_repeat_child_receipt!(d::AbstractDict; expected_contract_sha256::String=require_phase1b_repeat_contract())
    _exact_keys(d,("schema_version","status","mode","repeat_index","exit_code","component_relative_path","component_sha256","component_schema","component_status","evidence_sha256","telemetry_relative_path","telemetry_sha256","telemetry","contract_sha256","original_workspace_path","effective_launch_workspace_path","stdout_sha256","stderr_sha256","process_identity"),"child receipt")
    for (k,v) in (("schema_version","phase1b-p8-repeat-child-receipt-v1"),("component_relative_path","phase1b_p8_repeat_child.json"),("telemetry_relative_path","external_gpu_telemetry.json"),("contract_sha256",expected_contract_sha256)); _expect(d,k,v,"child receipt") end
    d["status"] in ("computed_unvalidated","failed") || error("child receipt status malformed")
    d["mode"] in ("analytic","default_like") && typeof(d["repeat_index"])===Int && d["repeat_index"] in 1:3 || error("child receipt mode/repeat malformed")
    typeof(d["exit_code"])===Int || error("child receipt exit code malformed")
    all(_sha256(get(d,k,nothing)) for k in ("telemetry_sha256","stdout_sha256","stderr_sha256")) || error("child receipt file hash malformed")
    d["component_sha256"] isa AbstractString || error("child receipt component hash malformed")
    d["component_schema"] isa AbstractString && d["component_status"] in ("computed_unvalidated","computed_incomplete","failed","missing","unreadable") || error("child receipt component state malformed")
    ev=d["evidence_sha256"]; ev isa AbstractDict || error("child receipt evidence hashes malformed")
    p=d["process_identity"]; p isa AbstractDict || error("child receipt process identity missing"); _exact_keys(p,("pid","started_utc","ended_utc","julia_process_identity","cuda_uuid"),"child receipt process identity"); _positive_integer(p["pid"]) || error("child receipt pid invalid")
    all(x->x isa AbstractString && !isempty(x),(p["started_utc"],p["ended_utc"],p["julia_process_identity"],p["cuda_uuid"])) || error("child receipt process identity malformed")
    t=d["telemetry"]; t isa AbstractDict && get(t,"pass",nothing) isa Bool || error("child receipt telemetry malformed")
    samples=get(t,"samples",nothing); samples isa AbstractVector && length(samples)>=2 || error("child receipt telemetry samples missing")
    all(s->s isa AbstractDict && get(s,"device_uuid",nothing)==p["cuda_uuid"] && get(s,"pid",nothing)==p["pid"],samples) || error("child receipt CUDA UUID/PID telemetry binding mismatch")
    if d["status"]=="computed_unvalidated"
        for (k,v) in (("exit_code",0),("component_schema","phase1b-p8-repeat-child-v1"),("component_status","computed_unvalidated")); _expect(d,k,v,"successful child receipt") end
        _sha256(d["component_sha256"]) || error("successful child receipt component hash malformed")
        Set(keys(ev))==Set(["cpu","gpu","cpu_raw","gpu_raw","cpu_oversolve","gpu_oversolve"]) && all(_sha256(v) for v in values(ev)) || error("successful child receipt evidence hashes malformed")
        get(t,"pass",false)===true || error("successful child receipt telemetry failed")
        any(get(s,"target_pid_present",false)===true for s in samples) || error("successful child receipt lacks nvidia-smi process-presence evidence")
    else
        status=d["component_status"]
        if status=="missing"
            isempty(d["component_sha256"]) && d["component_schema"]=="missing" && isempty(ev) || error("missing child component receipt is inconsistent")
        elseif status=="unreadable"
            _sha256(d["component_sha256"]) && d["component_schema"]=="unreadable" && isempty(ev) || error("unreadable child component receipt is inconsistent")
        elseif status=="computed_incomplete"
            _sha256(d["component_sha256"]) && d["component_schema"]=="phase1b-p8-repeat-child-v1" || error("incomplete computed child component receipt is inconsistent")
            allowed=Set(["cpu","gpu","cpu_raw","gpu_raw","cpu_oversolve","gpu_oversolve"])
            Set(keys(ev)) ⊆ allowed && length(ev)<6 && all(_sha256(v) for v in values(ev)) || error("incomplete computed child evidence hashes are inconsistent")
        else
            _sha256(d["component_sha256"]) && d["component_schema"]=="phase1b-p8-repeat-child-v1" || error("readable failed child component receipt is inconsistent")
            if status=="computed_unvalidated"
                Set(keys(ev))==Set(["cpu","gpu","cpu_raw","gpu_raw","cpu_oversolve","gpu_oversolve"]) && all(_sha256(v) for v in values(ev)) || error("failed wrapper receipt lost computed evidence hashes")
            else
                isempty(ev) || error("failed child component unexpectedly claims evidence")
            end
        end
    end
    d
end
function validate_phase1b_repeat_aggregate!(a::AbstractDict)
    _exact_keys(a,("schema_version","status","backend_id","namespace","input_identity","children","repeat_comparisons","failures"),"repeat aggregate")
    for (k,v) in (("schema_version","phase1b-p8-repeat-aggregate-v1"),("backend_id",phase1b_backend_id),("namespace",phase1b_repeat_namespace)); _expect(a,k,v,"repeat aggregate") end
    a["status"] in ("computed_unvalidated","failed") || error("repeat aggregate status invalid")
    a["input_identity"] isa AbstractDict && a["children"] isa AbstractVector && a["repeat_comparisons"] isa AbstractVector && a["failures"] isa AbstractVector || error("repeat aggregate structure malformed")
    if a["status"]=="computed_unvalidated"
        isempty(a["failures"]) && length(a["children"])==6 && length(a["repeat_comparisons"])==15 || error("successful repeat aggregate incomplete")
        validate_repeat_identities!(a["children"])
        ids=[get(get(c,"process_identity",Dict()),"julia_process_identity",nothing) for c in a["children"]]
        all(x->x isa String, ids) && length(unique(ids))==6 || error("aggregate lacks six distinct process identities")
        pids=[get(get(c,"process_identity",Dict()),"pid",nothing) for c in a["children"]]
        all(_positive_integer,pids) && length(unique(pids))==6 || error("aggregate lacks six distinct PIDs")
        uuids=[get(get(c,"process_identity",Dict()),"cuda_uuid",nothing) for c in a["children"]]
        all(x->x isa String && !isempty(x),uuids) && length(unique(uuids))==1 || error("aggregate GPU UUID is inconsistent")
    end
    a
end
function validate_repeat_identities!(entries)
    expected=Set((m,r) for m in ("analytic","default_like") for r in 1:3)
    all(entry isa AbstractDict && get(entry,"mode",nothing) in ("analytic","default_like") && typeof(get(entry,"repeat_index",nothing))===Int for entry in entries) || error("repeat identity type mismatch")
    observed=Set((entry["mode"],entry["repeat_index"]) for entry in entries)
    length(entries)==6 && length(observed)==6 && observed==expected || error("repeat identities are not exactly analytic/default_like x 1:3")
    return 6 + 9
end
function _validate_child_receipt(path::String)
    isfile(path) || error("child receipt missing: $path"); d=_json_object(path); dir=dirname(path); validate_phase1b_repeat_child_receipt!(d)
    component=normpath(joinpath(dir,d["component_relative_path"])); isfile(component) || error("child component missing"); sha256_file(component)==d["component_sha256"] || error("child component hash mismatch")
    c=_json_object(component); validate_phase1b_repeat_child!(c); c["status"]==d["component_status"] && c["mode"]==d["mode"] && c["repeat_index"]==d["repeat_index"] || error("component/receipt mode binding mismatch")
    r=c["repeat_identity"]
    r["contract_sha256"]==d["contract_sha256"] && r["pid"]==d["process_identity"]["pid"] && r["cuda_uuid"]==d["process_identity"]["cuda_uuid"] && r["julia_process_identity"]==d["process_identity"]["julia_process_identity"] || error("component/receipt process binding mismatch")
    evidence_files=Dict("cpu"=>"cpu_published.o5p8","gpu"=>"gpu_published.o5p8","cpu_raw"=>"cpu_raw.o5p8","gpu_raw"=>"gpu_raw.o5p8","cpu_oversolve"=>"cpu_oversolve.o5p8","gpu_oversolve"=>"gpu_oversolve.o5p8")
    for (name,leaf) in evidence_files
        claim=c["published_evidence"][name]
        claim["sha256"]==d["evidence_sha256"][name] || error("component/receipt evidence hash mismatch: $name")
        basename(String(claim["path"]))==leaf || error("component evidence path role mismatch: $name")
        evidence_path=joinpath(dir,leaf); isfile(evidence_path) && sha256_file(evidence_path)==claim["sha256"] || error("component evidence file hash mismatch: $name")
    end
    telemetry=normpath(joinpath(dir,d["telemetry_relative_path"])); isfile(telemetry) || error("child telemetry missing"); sha256_file(telemetry)==d["telemetry_sha256"] || error("child telemetry hash mismatch")
    td=_json_object(telemetry); td==d["telemetry"] || error("receipt telemetry payload mismatch")
    Dict("dir"=>dir,"receipt_path"=>path,"receipt_sha256"=>sha256_file(path),"component_path"=>component,"component_sha256"=>sha256_file(component),"mode"=>d["mode"],"repeat_index"=>d["repeat_index"],"process_identity"=>d["process_identity"],"evidence_sha256"=>d["evidence_sha256"],"component_evidence"=>c["published_evidence"],"source_sha256"=>c["environment"]["source_sha256"])
end

"""Aggregate six receipt-bound p=8 child artifacts; never reads a cache or solver column identity."""
function aggregate_p8_repeats(child_receipts::Vector{String}; output_dir::AbstractString=phase1b_output_dir())
    require_phase1b_repeat_contract(); length(child_receipts)==6 || error("repeat aggregate requires exactly six child receipts")
    cpu, unused, A, identity=_independent_models(); unused === nothing && error("unreachable model guard")
    entries=Any[]; failures=String[]; grouped=Dict{String,Vector{Any}}(); comparisons=Any[]; current_sources=_source_hashes()
    for receipt in child_receipts
        dir=dirname(receipt)
        try
            binding=_validate_child_receipt(receipt); dir=binding["dir"]
            meta=_read_repeat_meta(joinpath(dir,"repeat.meta")); mode=meta["mode"]; repeat_index=parse(Int,meta["repeat_index"])
            mode==binding["mode"] && repeat_index==binding["repeat_index"] || error("receipt and metadata identity mismatch")
            child_sources=binding["source_sha256"]
            Set(keys(child_sources))==Set(keys(current_sources)) || error("child/current source manifest key mismatch")
            all(child_sources[k]["sha256"]==current_sources[k]["sha256"] for k in keys(current_sources)) || error("child/current source manifest hash mismatch")
            contract_sha=require_phase1b_repeat_contract(); matrix_sha=identity["hamiltonian_matrix_sha256"]
            c=read_published_evidence(joinpath(dir,"cpu_published.o5p8");expected_role="cpu",expected_mode=mode,expected_repeat=repeat_index,expected_contract_sha256=contract_sha,expected_matrix_sha256=matrix_sha)
            g=read_published_evidence(joinpath(dir,"gpu_published.o5p8");expected_role="gpu",expected_mode=mode,expected_repeat=repeat_index,expected_contract_sha256=contract_sha,expected_matrix_sha256=matrix_sha)
            cr=read_published_evidence(joinpath(dir,"cpu_raw.o5p8");expected_role="cpu",expected_mode=mode,expected_repeat=repeat_index,expected_contract_sha256=contract_sha,expected_matrix_sha256=matrix_sha)
            gr=read_published_evidence(joinpath(dir,"gpu_raw.o5p8");expected_role="gpu",expected_mode=mode,expected_repeat=repeat_index,expected_contract_sha256=contract_sha,expected_matrix_sha256=matrix_sha)
            c["dimension"]==4450 && g["dimension"]==4450 && c["count"]==48 && g["count"]==48 || error("repeat evidence must be exact 4450x48")
            cr["dimension"]==4450 && gr["dimension"]==4450 && cr["count"]>=56 && gr["count"]>=56 || error("raw evidence must preserve the full solve")
            co=read_oversolve_values(joinpath(dir,"cpu_oversolve.o5p8");expected_role="cpu",expected_mode=mode,expected_repeat=repeat_index,expected_contract_sha256=contract_sha,expected_matrix_sha256=matrix_sha)
            go=read_oversolve_values(joinpath(dir,"gpu_oversolve.o5p8");expected_role="gpu",expected_mode=mode,expected_repeat=repeat_index,expected_contract_sha256=contract_sha,expected_matrix_sha256=matrix_sha)
            ev=binding["evidence_sha256"]
            claims=binding["component_evidence"]
            c["file_sha256"]==meta["cpu_binary_sha256"]==ev["cpu"] && g["file_sha256"]==meta["gpu_binary_sha256"]==ev["gpu"] || error("repeat binary file hash disagrees with metadata/receipt")
            co["sha256"]==meta["cpu_oversolve_sha256"]==ev["cpu_oversolve"] && go["sha256"]==meta["gpu_oversolve_sha256"]==ev["gpu_oversolve"] || error("oversolve hash disagrees with metadata/receipt")
            cr["file_sha256"]==meta["cpu_raw_sha256"]==ev["cpu_raw"] && gr["file_sha256"]==meta["gpu_raw_sha256"]==ev["gpu_raw"] || error("raw binary hash disagrees with metadata/receipt")
            for (name,parsed,filekey) in (("cpu",c,"file_sha256"),("gpu",g,"file_sha256"),("cpu_raw",cr,"file_sha256"),("gpu_raw",gr,"file_sha256"),("cpu_oversolve",co,"sha256"),("gpu_oversolve",go,"sha256"))
                parsed[filekey]==claims[name]["sha256"] && parsed["payload_sha256"]==claims[name]["payload_sha256"] || error("component/binary payload binding mismatch: $name")
            end
            cpu_raw_h=maximum(_raw_residuals(A,cr["values"],cr["vectors"])); gpu_raw_h=maximum(_raw_residuals(A,gr["values"],gr["vectors"]))
            cpu_raw_gram=norm(cr["vectors"]' * cr["vectors"] - I,2); gpu_raw_gram=norm(gr["vectors"]' * gr["vectors"] - I,2)
            cpu_raw_h <= RAW_H_RESIDUAL_TOL && gpu_raw_h <= RAW_H_RESIDUAL_TOL || error("aggregate raw H residual replay failed")
            cpu_raw_gram <= RAW_GRAM_TOL && gpu_raw_gram <= RAW_GRAM_TOL || error("aggregate raw Gram replay failed")
            complete_prefix(co["values"],COMPARISON_STATES).cutoff_action=="retained-closed-boundary" && complete_prefix(go["values"],COMPARISON_STATES).cutoff_action=="retained-closed-boundary" || error("independent 48/49 boundary is not closed")
            cl,cd=refine_eigensystem!(copy(c["values"]),copy(c["vectors"]),cpu.hmat,cpu.l2mat,cpu.c2mat)
            gl,gd=refine_eigensystem!(copy(g["values"]),copy(g["vectors"]),cpu.hmat,cpu.l2mat,cpu.c2mat)
            gd["max_h_residual"] <= max(10 * cd["max_h_residual"], 1e-8) || error("aggregate GPU H residual exceeds reapplied threshold")
            er=O5Phase1Common.Phase0Common.eigenvalue_error(c["values"],g["values"]); er<=1e-8 || error("aggregate direct eigenvalue gate failed")
            direct=labelled_projector_comparison(cl,gl)
            # Retain payloads only in-memory for comparisons; aggregate JSON
            # contains immutable summaries, never 4450x48 vector arrays.
            csum=Dict(k=>c[k] for k in ("file_sha256","payload_sha256","byte_count","dimension","count","mode","repeat_index"))
            gsum=Dict(k=>g[k] for k in ("file_sha256","payload_sha256","byte_count","dimension","count","mode","repeat_index"))
            entry=Dict("mode"=>mode,"repeat_index"=>repeat_index,"child_binding"=>binding,"process_identity"=>binding["process_identity"],"cpu_binary"=>csum,"gpu_binary"=>gsum,"cpu_oversolve"=>Dict("sha256"=>co["sha256"],"count"=>co["count"]),"gpu_oversolve"=>Dict("sha256"=>go["sha256"],"count"=>go["count"]),"cpu_refinement"=>cd,"gpu_refinement"=>gd,"direct_eigenvalue_error"=>er,"direct_projector"=>direct,
                "raw_replay"=>Dict("cpu_max_h_residual"=>cpu_raw_h,"gpu_max_h_residual"=>gpu_raw_h,"cpu_gram_operator_norm"=>cpu_raw_gram,"gpu_gram_operator_norm"=>gpu_raw_gram,
                    "cpu_file_sha256"=>cr["file_sha256"],"gpu_file_sha256"=>gr["file_sha256"],"cpu_payload_sha256"=>cr["payload_sha256"],"gpu_payload_sha256"=>gr["payload_sha256"],"cpu_count"=>cr["count"],"gpu_count"=>gr["count"]),
                "_gpu_values"=>g["values"],"_gpu_vectors"=>g["vectors"])
            push!(entries,entry); push!(get!(grouped,mode,Any[]),entry)
        catch err
            push!(failures,"child=$dir: "*sprint(showerror,err,catch_backtrace()))
        end
    end
    try
        validate_repeat_identities!(entries)
        identities=[e["process_identity"]["julia_process_identity"] for e in entries]
        length(unique(identities))==6 || error("six repeats do not have distinct process identities")
        length(unique(e["process_identity"]["pid"] for e in entries))==6 || error("six repeats do not have distinct PIDs")
        length(unique(e["process_identity"]["cuda_uuid"] for e in entries))==1 || error("repeat GPU UUID changed across children")
    catch err; push!(failures,sprint(showerror,err,catch_backtrace())) end
    # The two initialization modes are distinct inputs but must still give the
    # same complete labelled GPU subspaces.  Compare all nine cross-mode pairs.
    if length(get(grouped,"analytic",Any[]))==3 && length(get(grouped,"default_like",Any[]))==3
        for a in grouped["analytic"], b in grouped["default_like"]
            try
                spread=maximum(abs.(a["_gpu_values"]-b["_gpu_values"])); spread<=1e-10 || error("cross-mode eigenvalue spread exceeds 1e-10")
                al,_=refine_eigensystem!(copy(a["_gpu_values"]),copy(a["_gpu_vectors"]),cpu.hmat,cpu.l2mat,cpu.c2mat)
                bl,_=refine_eigensystem!(copy(b["_gpu_values"]),copy(b["_gpu_vectors"]),cpu.hmat,cpu.l2mat,cpu.c2mat)
                cmp=labelled_projector_comparison(al,bl;sine_tol=1e-7)
                push!(comparisons,Dict("kind"=>"cross_mode_gpu","modes"=>["analytic","default_like"],"repeats"=>[a["repeat_index"],b["repeat_index"]],"eigenvalue_spread"=>spread,"labelled_projector"=>cmp))
            catch err
                push!(failures,"cross-mode comparison: "*sprint(showerror,err,catch_backtrace()))
            end
        end
    end
    all(length(get(grouped,m,Any[]))==3 for m in ("analytic","default_like")) || push!(failures,"aggregate lacks three valid children for each mode")
    for (mode,group) in grouped
        length(group)==3 || continue
        sort!(group;by=x->x["repeat_index"])
        for j in 2:length(group), i in 1:j-1
            try
                a,b=group[i],group[j]; spread=maximum(abs.(a["_gpu_values"]-b["_gpu_values"])); spread<=1e-10 || error("repeat eigenvalue spread exceeds 1e-10")
                # Re-refine from persisted payloads, then compare labelled projectors.
                al,_=refine_eigensystem!(copy(a["_gpu_values"]),copy(a["_gpu_vectors"]),cpu.hmat,cpu.l2mat,cpu.c2mat)
                bl,_=refine_eigensystem!(copy(b["_gpu_values"]),copy(b["_gpu_vectors"]),cpu.hmat,cpu.l2mat,cpu.c2mat)
                cmp=labelled_projector_comparison(al,bl;sine_tol=1e-7)
                push!(comparisons,Dict("kind"=>"within_mode_gpu_repeat","mode"=>mode,"repeats"=>[a["repeat_index"],b["repeat_index"]],"eigenvalue_spread"=>spread,"labelled_projector"=>cmp))
            catch err
                push!(failures,"repeat comparison mode=$mode: "*sprint(showerror,err,catch_backtrace()))
            end
        end
    end
    isempty(failures) && length(comparisons)==15 || push!(failures,"successful aggregate requires exactly 6 within-mode plus 9 cross-mode comparisons")
    foreach(entries) do e; pop!(e,"_gpu_values",nothing); pop!(e,"_gpu_vectors",nothing) end
    component=Dict("schema_version"=>"phase1b-p8-repeat-aggregate-v1","status"=>isempty(failures) ? "computed_unvalidated" : "failed",
        "backend_id"=>phase1b_backend_id,"namespace"=>phase1b_repeat_namespace,"input_identity"=>identity,"children"=>entries,"repeat_comparisons"=>comparisons,"failures"=>failures)
    validate_phase1b_repeat_aggregate!(component)
    mkpath(output_dir); write_json(joinpath(output_dir,"phase1b_p8_repeat_aggregate.json"),component)
    isempty(failures) || error("Phase 1b p=8 repeat aggregate failed")
end

function _require_keys(d::AbstractDict, keys, label)
    for key in keys
        haskey(d, key) || error("$label missing required key $key")
    end
end

"""Project-local structural validator mirrored by schemas/phase1b_component_report.schema.json."""
function validate_phase1b_component!(component::AbstractDict)
    _require_keys(component, ("schema_version","status","batch","started_utc","backend_id","namespace","environment","input_identity","memory_preflight","rows","failures"), "component")
    component["schema_version"] == "phase1b-component-v2" || error("unexpected Phase 1b component schema")
    component["status"] in ("computed_unvalidated","failed") || error("invalid component status")
    component["backend_id"] == phase1b_backend_id || error("component backend identity mismatch")
    component["namespace"] == phase1b_namespace || error("component namespace mismatch")
    component["input_identity"] isa AbstractDict || error("component input identity missing")
    component["memory_preflight"] isa AbstractDict || error("component memory identity missing")
    if component["status"] == "computed_unvalidated"
        !isempty(component["input_identity"]) && !isempty(component["memory_preflight"]) || error("successful component lacks post-model input/memory identity")
    end
    component["rows"] isa AbstractVector || error("component rows must be an array")
    for row in component["rows"]
        row isa AbstractDict || error("component row is not an object")
        _require_keys(row, ("block_size","mode","status","artifact_identity"), "component row")
        row["artifact_identity"] isa AbstractDict || error("row artifact identity missing")
        if row["status"] == "computed_unvalidated"
            _require_keys(row, ("cpu","gpu","cpu_gpu_labelled_projector_comparison"), "successful component row")
            for side in ("cpu","gpu")
                isfinite(row[side]["raw_gram_operator_norm"]) && row[side]["raw_gram_operator_norm"] <= RAW_GRAM_TOL || error("successful $side row lacks raw Gram gate")
            end
        end
    end
    component["status"] == "failed" || isempty(component["failures"]) || error("success component has failures")
    component
end

function run_pilot(; block_sizes=[3, 4, 8], modes=[:analytic, :default_like])
    started = time_ns(); failures = String[]; rows = Any[]; candidates = Dict{Tuple{Int,Symbol},Dict{String,Any}}()
    environment = Dict{String,Any}(); identity = Dict{String,Any}(); memory = Dict{String,Any}()
    try
        require_phase1b_contract(); require_contract(); CUDA.functional() || error("CUDA is not functional")
        CUDA.allowscalar(false)
        block_sizes == sort(unique(block_sizes)) || error("block sizes must be sorted and unique")
        3 in block_sizes && 4 in block_sizes && 8 in block_sizes || error("pilot requires block sizes 3, 4, and 8")
        mode_symbols = Symbol[m === :default_like ? :default_like : m for m in modes]
        all(m -> m in (:analytic, :default_like), mode_symbols) || error("unsupported pilot mode")
        environment = Dict("cuda_functional" => CUDA.functional(), "scalar_indexing_disabled" => true,
            "versions" => O5Phase1Common.Phase0Common.package_versions(["FuzzifiED", "CUDA", "KrylovKit"]),
            "source_sha256" => _source_hashes(), "project_provenance" => provenance())
        cpu, unused_gpu, A, identity = _independent_models()
        unused_gpu === nothing && error("unreachable independent GPU model guard")
        external = parse(Int, get(ENV, "PHASE1B_EXTERNAL_USED_BYTES", "0"))
        projected = conservative_memory_estimate(A, SOLVE_STATES; vectors=KRYLOV_DIM + SOLVE_STATES + 16)
        memory_gate = phase1_memory_gate(projected["conservative_total_bytes"]; external_used_bytes=external)
        memory = Dict("estimate" => projected, "gate" => memory_gate)
        for p in block_sizes, mode in mode_symbols
            try
                row = _run_case(cpu, A, p, mode)
                # Retain levels only long enough for p=4/p=8 sensitivity gates.
                # Reconstruct them from the retained prepared payload below.
                if p == 3
                    push!(failures, "negative control p=3 unexpectedly passed for mode=$mode")
                    row["status"] = "unexpected_negative_control_pass"
                else
                    candidates[(p, mode)] = row
                end
                push!(rows, row)
            catch err
                failure = sprint(showerror, err, catch_backtrace())
                negative_gate = p == 3 ? _negative_control_gate(failure) : nothing
                if negative_gate !== nothing
                    push!(rows, Dict("block_size" => p, "mode" => string(mode), "status" => "expected_negative_control_failure",
                        "negative_control_gate" => negative_gate, "failure" => failure,
                        "artifact_identity" => _failed_artifact_identity(p,mode,1,failure)))
                else
                    push!(failures, "p=$p mode=$mode: $failure")
                    push!(rows, Dict("block_size" => p, "mode" => string(mode), "status" => "failed", "failure" => failure,
                        "artifact_identity" => _failed_artifact_identity(p,mode,1,failure)))
                end
            end
            GC.gc(); CUDA.reclaim(); CUDA.synchronize()
        end
        sensitivities = Any[]
        for mode in mode_symbols
            report = Dict{String,Any}("mode" => string(mode), "p4_status" => get(candidates,(4,mode),nothing) === nothing ? "missing" : "available",
                "p8_status" => get(candidates,(8,mode),nothing) === nothing ? "missing" : "available")
            if !(haskey(candidates, (4, mode)) && haskey(candidates, (8, mode)))
                report["status"] = "failed"; report["gate"] = "candidate_presence"; report["failure"] = "missing p=4 or p=8 candidate"
                push!(failures, "p4-vs-p8 sensitivity missing candidate for mode=$mode")
            else
                report["status"] = "computed"
                for (side,key) in (("cpu","_cpu_levels"),("gpu","_gpu_levels"))
                    try
                        report[side] = Dict("status" => "pass", "comparison" => labelled_projector_comparison(candidates[(4,mode)][key], candidates[(8,mode)][key]))
                    catch err
                        failure = sprint(showerror, err, catch_backtrace())
                        report[side] = Dict("status" => "failed", "gate" => "complete_labelled_projector_sensitivity", "failure" => failure)
                        report["status"] = "failed"; push!(failures, "p4-vs-p8 $side sensitivity mode=$mode: $failure")
                    end
                end
            end
            push!(sensitivities, report)
        end
        foreach(_strip_transient!, rows)
        component = Dict("schema_version" => "phase1b-component-v2", "status" => isempty(failures) ? "computed_unvalidated" : "failed",
            "batch" => "N6_00p", "started_utc" => utc_now(), "end_to_end_seconds" => (time_ns() - started) / 1e9,
            "backend_id" => phase1b_backend_id, "namespace" => phase1b_namespace, "environment" => environment,
            "input_identity" => identity, "memory_preflight" => memory, "sensitivity" => sensitivities,
            "rows" => rows, "failures" => failures)
        validate_phase1b_component!(component)
        write_json(joinpath(phase1b_output_dir(), "phase1b_N6_00p.json"), component)
    catch err
        push!(failures, sprint(showerror, err, catch_backtrace()))
        foreach(_strip_transient!, rows)
        component = Dict("schema_version" => "phase1b-component-v2", "status" => "failed", "batch" => "N6_00p",
            "started_utc" => utc_now(), "end_to_end_seconds" => (time_ns() - started) / 1e9,
            "backend_id" => phase1b_backend_id, "namespace" => phase1b_namespace, "environment" => environment,
            "input_identity" => identity, "memory_preflight" => memory, "sensitivity" => Any[], "rows" => rows, "failures" => failures)
        validate_phase1b_component!(component)
        mkpath(phase1b_output_dir()); write_json(joinpath(phase1b_output_dir(), "phase1b_N6_00p.json"), component)
    end
    isempty(failures) || error("Phase 1b N=6 00p pilot failed")
end

end # module
