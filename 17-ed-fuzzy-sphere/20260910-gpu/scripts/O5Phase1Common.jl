module O5Phase1Common

"""Contract-bound helpers for the local Phase 1 ordinary-O(5) CUDA harness.

The O(5) construction below is adapted from the audited source revision named
in `docs/ai/phase1-o5-contract.json`.  It is deliberately self-contained: no
runtime include or cache lookup reaches into the mutable research worktree.
"""

using Dates
using LinearAlgebra
using SHA
using SparseArrays
using FuzzifiED

include(joinpath(@__DIR__, "Phase0Common.jl"))
include(joinpath(@__DIR__, "SafeFuzzifiedCPU.jl"))
using .Phase0Common
using .SafeFuzzifiedCPU

export COARSE_SECTORS, CONTRACT_RELATIVE_PATH, contract_path, sha256_file,
       require_contract, o5_sector_tag, build_o5_sector, active_basis_fingerprint,
       active_basis_exact_equal,
       terms_sha256, sparse_matrix_sha256, validate_solver_request,
       complete_prefix, labelled_projector_comparison, explicit_initvec,
       finite_eigensystem!, refine_eigensystem!, payload_sha256, conservative_memory_estimate,
       phase1_memory_gate, phase1_component, phase1_output_dir,
       provenance, cpu_backend_id, gpu_backend_id, cache_identity, reject_collision,
       json_safe, write_json, utc_now, safe_native_get_eigensystem, effective_ncv

const CONTRACT_RELATIVE_PATH = joinpath("docs", "ai", "phase1-o5-contract.json")
const COARSE_SECTORS = (
    (tag="00p", q1=0, q2=0, parity=0, ry=1, published=48),
    (tag="00m", q1=0, q2=0, parity=0, ry=-1, published=96),
    (tag="10p", q1=1, q2=0, parity=1, ry=1, published=48),
    (tag="10m", q1=1, q2=0, parity=1, ry=-1, published=48),
    (tag="20p", q1=2, q2=0, parity=0, ry=1, published=48),
    (tag="20m", q1=2, q2=0, parity=0, ry=-1, published=48),
    (tag="11m", q1=1, q2=1, parity=0, ry=-1, published=24),
)
const cpu_backend_id = "fuzzified-native-arpack-safe-buffer-fp64-v1"
const gpu_backend_id = "fuzzified-1.3.0-upstream-cuda-krylovkit-fp64-v1"
const FROZEN_SOURCE_HASHES = Dict(
    "o5_vector_scan.jl" => "f031edeb1eff7195748bd19ce7099fff61fc64b7294452e815c99a7fd25d3ce8",
    "o5_fitzpatrick_generator.jl" => "c6e99203d231bb3699f16e458cecc71bf39be63eef7c88d17e4d9b9cbcc5ba3b",
    "o5_fitzpatrick_hotstart.jl" => "042b609fc5936074b5d2352ee649ac21398738e55a62138d4c7651122f65cb00",
    "o5_fitzpatrick_eigencache.jl" => "f092fa3d0a21dcb1cde38c17d7920f947dfb689d6e1248550730d21a3316f79b",
    "compare_fitzpatrick_n67_cache_subspaces.jl" => "aeb2ee2b1255aa31fc4f2ab82a986deb0aabf8cc4e4d000f5035f83fb728d91d",
)

contract_path() = normpath(joinpath(@__DIR__, "..", CONTRACT_RELATIVE_PATH))
sha256_file(path::AbstractString) = open(io -> bytes2hex(sha256(io)), path, "r")
phase1_output_dir() = get(ENV, "PHASE1_OUTPUT", joinpath(@__DIR__, "..", "results", "adhoc-phase1"))

function require_contract(; path=contract_path(), expected_sha256=get(ENV, "PHASE1_CONTRACT_SHA256", ""))
    isfile(path) || error("Phase 1 contract is missing: $path")
    digest = sha256_file(path)
    isempty(expected_sha256) || digest == lowercase(expected_sha256) ||
        error("Phase 1 contract SHA-256 mismatch: expected $expected_sha256, got $digest")
    occursin("\"scope_id\": \"o5-vector-highest-weight-v1\"", read(path, String)) ||
        error("Phase 1 contract has an unexpected scope_id")
    return digest
end

o5_sector_tag(s) = s.tag

function _mat_one(nf, i, j)
    out = zeros(Float64, nf, nf); out[i, j] = 1.0; out
end

"""Build one O(5) sector and its terms afresh (source: o5_vector_scan.jl).

No basis, terms, or OpMat object is reused between CPU, dense, and GPU paths.
"""
function build_o5_sector(nm::Integer, spec; observables::Bool=true)
    nm >= 3 || error("N must be at least 3")
    nf, no, ne = 6, 6 * Int(nm), Int(nm)
    no <= 63 || error("O(5) Int64 bitstring encoding requires 6*N <= 63")
    FuzzifiED.ElementType = Float64
    FuzzifiED.ObsNormRadSq = nm
    qnd = [
        GetNeQNDiag(no), GetLz2QNDiag(nm, nf),
        GetFlavQNDiag(nm, nf, Dict(1 => 1, 2 => -1)),
        GetFlavQNDiag(nm, nf, Dict(3 => 1, 4 => -1), 2),
        GetFlavQNDiag(nm, nf, Dict(f => 1 for f in 1:5), 0, 2),
    ]
    ryqn = GetRotyQNOffd(nm, nf)
    confs = Confs(no, [ne, 0, spec.q1, spec.q2, spec.parity], qnd)
    basis = Basis(confs, [spec.ry], [ryqn])
    basis.dim > 2 || error("sector $(spec.tag) has invalid tiny dimension $(basis.dim)")
    matu = Matrix{ComplexF64}(I, nf, nf)
    for i in (1, 3)
        matu[i:i+1, i:i+1] = [1/sqrt(2) 1/sqrt(2); im/sqrt(2) -im/sqrt(2)]
    end
    mat0 = _mat_one(nf, nf, nf)
    mata = [matu' * (_mat_one(nf, i, j) - _mat_one(nf, j, i)) * matu
            for i in 1:4 for j in i+1:5]
    matv = [matu' * (_mat_one(nf, i, nf) + _mat_one(nf, nf, i)) * matu for i in 1:5]
    obsne = GetDensityObs(nm, nf)
    obsv = GetDensityObs.(nm, nf, matv)
    density = GetIntegral(obsne' * obsne)
    gradient = GetIntegral(obsv' * Laplacian.(obsv))
    field = GetPolTerms(nm, nf, mat0)
    hterms = SimplifyTerms(density - 0.197 * gradient - 0.0985 * field)
    l2terms, c2terms = GetL2Terms(nm, nf), 2 * GetC2Terms(nm, nf, mata)
    hmat = OpMat(Operator(basis, hterms); disp_std=false)
    l2mat = observables ? OpMat(Operator(basis, l2terms); disp_std=false) : nothing
    c2mat = observables ? OpMat(Operator(basis, c2terms); disp_std=false) : nothing
    return (nm=Int(nm), nf=nf, no=no, ne=ne, spec=spec, confs=confs, basis=basis,
        density_terms=density, gradient_terms=gradient, field_terms=field,
        hterms=hterms, hmat=hmat, l2terms=l2terms, c2terms=c2terms,
        l2mat=l2mat, c2mat=c2mat)
end

function _streamhash(emit)
    ctx, buffer = SHA.SHA2_256_CTX(), IOBuffer()
    drain(force=false) = (position(buffer) >= 65536 || force) && SHA.update!(ctx, take!(buffer))
    emit(buffer, drain); drain(true); bytes2hex(SHA.digest!(ctx))
end

"""Hash active basis coordinates; reject inactive or malformed coordinate data."""
function active_basis_fingerprint(basis)
    dim, ncf = Int(basis.dim), Int(basis.cfs.ncf)
    conf = basis.cfs.conf
    dim > 0 && length(conf) == ncf && length(basis.cfgr) == ncf || error("invalid basis dimensions")
    length(basis.cffac) == ncf && length(basis.grsz) == dim || error("invalid basis arrays")
    size(basis.grel) == (basis.szz, dim) || error("invalid basis group coordinates")
    reps, seen = fill(ncf + 1, dim), falses(ncf)
    for group in 1:dim
        1 <= basis.grsz[group] <= basis.szz || error("invalid active basis group size")
        norm2 = 0.0
        for member in 1:basis.grsz[group]
            id = basis.grel[member, group]
            1 <= id <= ncf && !seen[id] && basis.cfgr[id] == group || error("invalid active basis member")
            coeff = basis.cffac[id]
            isfinite(coeff) && abs(coeff) > 1e-14 || error("nonfinite active basis coefficient")
            norm2 += abs2(coeff); reps[group] = min(reps[group], id); seen[id] = true
        end
        abs(norm2 - 1) <= 2e-12 || error("basis group is not normalized")
    end
    all(id -> seen[id] ? 1 <= basis.cfgr[id] <= dim : basis.cfgr[id] == -1, eachindex(conf)) ||
        error("active basis coverage mismatch")
    structure = _streamhash() do io, drain
        write(io, Int64(dim), Int64(ncf), Int64(basis.cfs.no))
        for id in eachindex(conf)
            canonical = basis.cfgr[id] > 0 ? conf[reps[basis.cfgr[id]]] : Int64(-1)
            write(io, Int64(conf[id]), Int64(canonical)); drain()
        end
    end
    # `structure_sha256` is the historical Phase-1 identity.  New backend
    # routes must additionally bind every active reduced-basis coordinate;
    # keeping the old digest stable avoids rewriting the frozen Phase-1
    # evidence solely because its reviewer requested stronger provenance.
    full_active = _streamhash() do io, drain
        write(io, Int64(dim), Int64(ncf), Int64(basis.cfs.no), Int64(basis.szz))
        for id in eachindex(conf)
            # Inactive `cffac` slots are not semantic coordinates and may be
            # uninitialized by upstream construction.  Bind their conf/cfgr
            # state only; bind every active `grel`/`cffac` pair below.
            write(io, Int64(conf[id]), Int64(basis.cfgr[id])); drain()
        end
        for group in 1:dim
            write(io, Int64(basis.grsz[group]))
            for member in 1:basis.grsz[group]
                id = basis.grel[member, group]
                write(io, Int64(id), Float64(basis.cffac[id])); drain()
            end
        end
    end
    return (structure_sha256=structure, full_active_sha256=full_active, configuration_sha256=_streamhash() do io, drain
        for x in conf; write(io, Int64(x)); drain(); end
    end, basis_dimension=dim, configuration_count=ncf)
end

"""Exact equality of every configuration and active symmetry-reduced coordinate."""
function active_basis_exact_equal(a, b)
    a.dim == b.dim && a.szz == b.szz && a.cfs.no == b.cfs.no &&
        a.cfs.ncf == b.cfs.ncf && a.cfs.conf == b.cfs.conf &&
        a.cfgr == b.cfgr && a.grsz == b.grsz || return false
    for group in 1:a.dim, member in 1:a.grsz[group]
        ia, ib = a.grel[member, group], b.grel[member, group]
        ia == ib && a.cffac[ia] == b.cffac[ib] || return false
    end
    return true
end

function terms_sha256(terms)
    _streamhash() do io, drain
        write(io, Int64(length(terms)))
        for term in terms
            isfinite(term.coeff) || error("nonfinite Hamiltonian term")
            write(io, ComplexF64(term.coeff), Int64(length(term.cstr)))
            for c in term.cstr; write(io, Int64(c)); end
            drain()
        end
    end
end

function sparse_matrix_sha256(A::SparseMatrixCSC)
    all(isfinite, A.nzval) || error("nonfinite Hamiltonian matrix")
    _streamhash() do io, drain
        write(io, Int64(size(A, 1)), Int64(size(A, 2)), Int64(nnz(A)))
        for x in A.colptr; write(io, Int64(x)); end
        for x in A.rowval; write(io, Int64(x)); end
        for x in A.nzval; write(io, Float64(x)); end
        drain(true)
    end
end

function validate_solver_request(; requested::Integer, solver_states::Integer, dim::Integer,
    ncv::Integer, tol::Real=1e-8, active_basis_sha256::AbstractString, require_oversolve=false)
    isfinite(tol) && tol == 1e-8 || error("Phase 1 eig_tol is fixed at 1e-8")
    occursin(r"^[0-9a-f]{64}$", active_basis_sha256) || error("active basis fingerprint missing or malformed")
    1 <= requested <= dim - 2 || error("requested states must be within safe ARPACK range")
    requested <= solver_states <= dim - 2 || error("solver state count is invalid")
    !require_oversolve || solver_states > requested || error("explicit validation oversolve is required")
    actual = effective_ncv(ncv, solver_states, dim)
    actual >= solver_states + 2 || error("effective ncv must be at least solver_states+2")
    return actual
end

"""Return the largest complete-cluster prefix below a requested comparison limit.

If the limit straddles a degenerate cluster, the entire cluster is excluded,
matching the audited N=6/N=7 source comparison rather than retaining a partial
multiplet.  The oversolve tail proves whether the limit itself is a boundary.
"""
function complete_prefix(values::AbstractVector, prefix::Integer; tol=1e-9)
    all(isfinite, values) || error("nonfinite eigenvalue")
    1 <= prefix < length(values) || error("prefix must have explicit oversolve tail")
    p = sortperm(values); ordered = Float64.(values[p])
    clusters = UnitRange{Int}[]; firsti = 1
    for i in 2:length(ordered)
        if ordered[i] - ordered[firsti] > tol
            push!(clusters, firsti:i-1); firsti = i
        end
    end
    push!(clusters, firsti:length(ordered))
    cutoff_cluster = only(filter(c -> first(c) <= prefix <= last(c), clusters))
    validated = last(cutoff_cluster) == prefix ? prefix : first(cutoff_cluster) - 1
    validated >= 1 || error("comparison limit leaves no complete energy cluster")
    excluded = validated == prefix ? nothing : Dict(
        "first_state" => first(cutoff_cluster), "last_state" => last(cutoff_cluster),
        "rank" => length(cutoff_cluster), "energy_minimum" => ordered[first(cutoff_cluster)],
        "energy_maximum" => ordered[last(cutoff_cluster)],
        "reason" => "cutoff-straddling-energy-cluster")
    return (indices=p[1:validated], clusters=clusters, energy_cluster_tolerance=tol,
        comparison_state_limit=prefix, validated_state_count=validated,
        cutoff_action=validated == prefix ? "retained-closed-boundary" : "excluded-straddling-cluster",
        excluded_cutoff_cluster=excluded)
end

function explicit_initvec(dim::Integer)
    v = Float64[sin(0.37*i) + cos(0.11*i) for i in 1:dim]
    v ./= norm(v); all(isfinite, v) || error("nonfinite explicit initvec"); v
end

function finite_eigensystem!(values, vectors)
    all(isfinite, values) || error("nonfinite eigenvalues")
    all(isfinite, vectors) || error("nonfinite eigenvectors")
    size(vectors, 2) == length(values) || error("eigenvalue/vector count mismatch")
    return nothing
end

function _cluster_indices(values; tol)
    order = sortperm(values); result = Vector{Vector{Int}}()
    for index in order
        if isempty(result) || values[index] - values[first(last(result))] > tol
            push!(result, [index])
        else
            push!(last(result), index)
        end
    end
    result
end

function _project_operator(op, q::AbstractMatrix{Float64})
    acted = Matrix{Float64}(undef, size(q, 1), size(q, 2))
    for j in axes(q, 2)
        acted[:, j] = op * Vector(view(q, :, j))
    end
    projected = q' * acted
    return Symmetric((projected + projected') / 2)
end

"""Source-faithful degeneracy repair: no cross-energy-cluster mixing."""
function refine_eigensystem!(values::AbstractVector{Float64}, states::AbstractMatrix{Float64}, hmat, l2mat, c2mat;
    eig_tol=1e-8, energy_tol=1e-9, l2_tol=1e-8, residual_tol=1e-6)
    finite_eigensystem!(values, states); dim, count = size(states)
    opdim(op) = hasproperty(op,:dimd) ? Int(getproperty(op,:dimd)) : size(op,1)
    dim == opdim(hmat) == opdim(l2mat) == opdim(c2mat) || error("operator/state dimension mismatch")
    normed = [norm(view(states,:,i)) for i in 1:count]
    all(x -> isfinite(x) && x > 0, normed) || error("zero/nonfinite eigensystem norm")
    states ./= reshape(normed, 1, :)
    clusters = _cluster_indices(values; tol=energy_tol)
    clusterof = zeros(Int,count); for (i,c) in enumerate(clusters); clusterof[c] .= i; end
    for j in 2:count, i in 1:j-1
        clusterof[i] == clusterof[j] && continue
        abs(dot(view(states,:,i),view(states,:,j))) <= 1e-6 || error("cross-energy-cluster overlap prevents refinement")
    end
    minsv, resolved = 1.0, 0
    for indices in clusters
        length(indices) == 1 && continue
        block = Matrix{Float64}(states[:,indices]); d = svd(block; full=false)
        ranktol = max(size(block)...) * eps(Float64) * maximum(d.S)
        minimum(d.S) > ranktol || error("rank-deficient energy cluster")
        minsv = min(minsv, minimum(d.S)); q = d.U
        lproj = _project_operator(l2mat, q)
        le = eigen(lproj); q = q * le.vectors
        for lindices in _cluster_indices(le.values; tol=l2_tol)
            length(lindices) == 1 && continue
            qq = q[:,lindices]; cproj = _project_operator(c2mat, qq)
            q[:,lindices] = qq * eigen(cproj).vectors
        end
        states[:,indices] = q; resolved += 1
    end
    levels = NamedTuple[]; hres=Float64[]; lres=Float64[]; cres=Float64[]
    for i in 1:count
        v = Vector{Float64}(view(states, :, i)); v ./= norm(v); states[:, i] = v
        hv, lv, cv = hmat*v, l2mat*v, c2mat*v
        energy, l2, c2 = real(dot(v,hv)), real(dot(v,lv)), real(dot(v,cv))
        hr = norm(hv-energy*v)/max(norm(hv),abs(energy),1.0); lr, cr = norm(lv-l2*v), norm(cv-c2*v)
        all(isfinite, (energy,l2,c2,hr,lr,cr)) || error("nonfinite refined observable")
        hr <= residual_tol && lr <= residual_tol && cr <= residual_tol ||
            error("refined H/L2/C2 residual gate failed at state $i: h=$hr, l2=$lr, c2=$cr, tolerance=$residual_tol, energy=$energy")
        ell = round(Int,(-1+sqrt(max(0.0,1+4l2)))/2)
        values[i] = energy
        push!(levels,(energy=Float64(energy),l2=Float64(l2),c2=Float64(c2),ell=ell,state=Vector{Float64}(v),h_residual=hr,l2_residual=lr,c2_residual=cr))
        push!(hres,hr); push!(lres,lr); push!(cres,cr)
    end
    gram = opnorm(states' * states - I,2); gram <= 1e-10 || error("refined Gram orthogonality gate failed")
    sort!(levels;by=x->x.energy)
    return levels, Dict("energy_cluster_tolerance"=>energy_tol,"l2_cluster_tolerance"=>l2_tol,"clusters_resolved"=>resolved,
        "minimum_cluster_singular"=>minsv,"max_h_residual"=>maximum(hres),"max_l2_residual"=>maximum(lres),"max_c2_residual"=>maximum(cres),"gram_operator_norm"=>gram)
end

function _label_blocks(levels, indices, tol)
    blocks = Vector{Vector{Int}}()
    for i in sort(indices; by=i->(levels[i].ell,levels[i].l2,levels[i].c2))
        if isempty(blocks)
            push!(blocks,[i]); continue
        end
        ref=levels[first(last(blocks))]
        levels[i].ell == ref.ell && abs(levels[i].l2-ref.l2)<=tol && abs(levels[i].c2-ref.c2)<=tol ? push!(last(blocks),i) : push!(blocks,[i])
    end
    blocks
end

"""Compare full L2/C2-labelled projectors; repeated labels are one rank-k block."""
function labelled_projector_comparison(cpu, gpu; energy_tol=1e-9, label_tol=1e-7, sine_tol=1e-6)
    length(cpu)==length(gpu) || error("CPU/GPU state count mismatch")
    tagged=vcat([(x.energy,:cpu,i) for (i,x) in enumerate(cpu)],[(x.energy,:gpu,i) for (i,x) in enumerate(gpu)])
    sort!(tagged;by=x->(x[1],x[2],x[3])); clusters=Vector{Vector{typeof(first(tagged))}}()
    for x in tagged
        if isempty(clusters) || x[1] - first(last(clusters))[1] > energy_tol
            push!(clusters, [x])
        else
            push!(last(clusters), x)
        end
    end
    reports=Any[]; maxsine=0.0
    for members in clusters
        ci=sort([x[3] for x in members if x[2]==:cpu]); gi=sort([x[3] for x in members if x[2]==:gpu])
        length(ci)==length(gi) || error("CPU/GPU energy-cluster rank mismatch")
        cb,gb=_label_blocks(cpu,ci,label_tol),_label_blocks(gpu,gi,label_tol); used=falses(length(gb)); blocks=Any[]
        for block in cb
            a=cpu[first(block)]; candidates=[k for k in eachindex(gb) if !used[k] && length(gb[k])==length(block) && gpu[first(gb[k])].ell==a.ell && abs(gpu[first(gb[k])].l2-a.l2)<=label_tol && abs(gpu[first(gb[k])].c2-a.c2)<=label_tol]
            length(candidates)==1 || error("unmatched/ambiguous whole L2/C2 labelled block")
            k=only(candidates); used[k]=true; U=hcat((cpu[i].state for i in block)...); V=hcat((gpu[i].state for i in gb[k])...)
            Qu,Qv=qr(U).Q[:,1:length(block)],qr(V).Q[:,1:length(block)]; sv=clamp.(svdvals(Qu'*Qv),0.0,1.0); sine=sqrt(max(0.0,1-minimum(sv)^2))
            joinedsv=svdvals(hcat(Qu,Qv)); ranktol=sine_tol*maximum(joinedsv); unionrank=count(>(ranktol),joinedsv)
            unionrank==length(block) || error("labelled-block projector rank mismatch: energy=$(a.energy), ell=$(a.ell), l2=$(a.l2), c2=$(a.c2), expected=$(length(block)), union_rank=$unionrank, rank_tolerance=$ranktol, principal_sine=$sine")
            sine<=sine_tol || error("labelled-block principal sine exceeds tolerance: energy=$(a.energy), ell=$(a.ell), l2=$(a.l2), c2=$(a.c2), sine=$sine, tolerance=$sine_tol")
            maxsine=max(maxsine,sine); push!(blocks,Dict("ell"=>a.ell,"l2"=>a.l2,"c2"=>a.c2,"rank"=>length(block),"principal_sine"=>sine,"union_rank"=>unionrank))
        end
        all(used) || error("unmatched candidate labelled block")
        push!(reports,Dict("energy_minimum"=>first(members)[1],"energy_diameter"=>last(members)[1]-first(members)[1],"rank"=>length(ci),"labelled_blocks"=>blocks))
    end
    Dict("energy_cluster_tolerance"=>energy_tol,"label_tolerance"=>label_tol,"clusters"=>reports,"max_principal_sine"=>maxsine)
end

function payload_sha256(values, vectors)
    finite_eigensystem!(values,vectors)
    _streamhash() do io, drain
        write(io,Int64(length(values)),Int64(size(vectors,1)),Int64(size(vectors,2)))
        for x in values; write(io,Float64(x)); drain(); end
        for x in vectors; write(io,Float64(x)); drain(); end
    end
end

function conservative_memory_estimate(A::SparseMatrixCSC, solverstates::Integer; vectors=max(2*solverstates,solverstates+10))
    dim=Int(size(A,1)); full_csc=2*nnz(A)*(sizeof(Float64)+sizeof(Int64))+sizeof(Int64)*(dim+1)
    krylov=sizeof(Float64)*dim*(vectors+solverstates+16); workspace=256*2^20
    Dict("full_csc_bytes"=>full_csc,"krylov_and_state_bytes"=>krylov,"workspace_safety_bytes"=>workspace,"conservative_total_bytes"=>Base.checked_add(Base.checked_add(full_csc,krylov),workspace))
end

function phase1_memory_gate(estimated_bytes::Integer; external_used_bytes::Integer=0)
    gate = Phase0Common.memory_gate(estimated_bytes; current_used_bytes=external_used_bytes, default_gib=7.2, diagnostic=false)
    gate["pass"] || error("Phase 1 7.2 GiB fail-closed memory gate rejected run")
    gate
end

function phase1_component(batch; started_utc=utc_now(), environment=Dict(), metrics=Dict(), failures=String[])
    data = Dict("schema_version"=>"phase1-component-v1", "status"=>isempty(failures) ? "computed_unvalidated" : "failed",
        "batch"=>batch, "started_utc"=>started_utc, "command"=>get(ENV,"PHASE1_COMMAND","direct Julia invocation"),
        "environment"=>environment, "metrics"=>metrics, "failures"=>failures)
    write_json(joinpath(phase1_output_dir(), "phase1_$(batch).json"), data)
end

function provenance()
    root = normpath(joinpath(@__DIR__, "..")); project, manifest = joinpath(root,"Project.toml"), joinpath(root,"Manifest.toml")
    git(args...) = try readchomp(`git -C $root $args`) catch; "unavailable" end
    Dict("contract_sha256"=>require_contract(), "project_sha256"=>sha256_file(project), "manifest_sha256"=>sha256_file(manifest),
        "source_sha256"=>Dict("harness"=>Dict("O5Phase1Common.jl"=>sha256_file(@__FILE__), "SafeFuzzifiedCPU.jl"=>sha256_file(joinpath(@__DIR__,"SafeFuzzifiedCPU.jl"))), "frozen_source"=>FROZEN_SOURCE_HASHES),
        "git_branch"=>git("branch", "--show-current"), "git_head"=>git("rev-parse", "HEAD"), "git_status"=>git("status", "--short"),
        "julia_version"=>string(VERSION), "fuzzified_version"=>string(Base.pkgversion(FuzzifiED)))
end

function cache_identity(; backend_id, namespace, N, sector, basis, term_sha, matrix_sha, requested, solver_states, returned, published, ncv, seed_identity, payload_sha256)
    backend_id in (cpu_backend_id, gpu_backend_id) || error("unknown Phase 1 backend identity")
    startswith(namespace, "phase1/o5-vector-highest-weight-v1/") || error("invalid Phase 1 cache namespace")
    for (name, digest) in (("active basis", basis.structure_sha256), ("Hamiltonian terms", term_sha),
                           ("Hamiltonian matrix", matrix_sha), ("eigensystem payload", payload_sha256))
        occursin(r"^[0-9a-f]{64}$", digest) || error("missing or malformed $name SHA-256")
    end
    !isempty(seed_identity) || error("missing seed identity")
    1 <= published <= requested <= solver_states <= returned || error("invalid cache state-count identity")
    ncv >= solver_states + 2 || error("invalid cache effective ncv")
    Dict("scope_id"=>"o5-vector-highest-weight-v1", "backend_id"=>backend_id, "namespace"=>namespace,
        "N"=>N,"sector"=>sector,"basis_dimension"=>basis.basis_dimension,"configuration_count"=>basis.configuration_count,
        "active_basis_structure_sha256"=>basis.structure_sha256,"hamiltonian_terms_sha256"=>term_sha,"hamiltonian_matrix_sha256"=>matrix_sha,
        "requested_states"=>requested,"solver_states"=>solver_states,"returned_states"=>returned,"published_states"=>published,"effective_ncv"=>ncv,
        "eig_tol"=>1e-8,"seed_identity"=>seed_identity,"project_sha256"=>provenance()["project_sha256"],
        "manifest_sha256"=>provenance()["manifest_sha256"],"source_sha256"=>FROZEN_SOURCE_HASHES,
        "julia_version"=>string(VERSION),"fuzzified_version"=>string(Base.pkgversion(FuzzifiED)),
        "cuda_version"=>get(ENV,"PHASE1_CUDA_VERSION","runtime-recorded-by-runner"),"payload_sha256"=>payload_sha256)
end

function reject_collision(cpu::AbstractDict, gpu::AbstractDict)
    cpu["backend_id"] != gpu["backend_id"] || error("CPU/GPU backend identity collision")
    cpu["namespace"] != gpu["namespace"] || error("CPU/GPU cache namespace collision")
    return true
end

const json_safe = Phase0Common.json_safe
const write_json = Phase0Common.write_json
const utc_now = Phase0Common.utc_now

end # module
