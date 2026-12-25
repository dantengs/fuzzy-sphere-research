#!/usr/bin/env julia

# N=10 cache-only scientific preflight and external-OPE adapter.
#
# This adapter never diagonalizes, reads bootstrap inputs, or selects a state
# by energy proximity. It deserializes the frozen old weight-11 and
# full-spectrum zero caches, verifies hashes and payload identities, and
# materializes signed complex K†K vacuum/S/stress/T_G/T_F roles named by the
# lock. It fails closed only if the separate V-control cache/operator contract
# required for VVT is absent. The odd-V forbidden controls are exact
# particle-hole parity zeros and require no spurious endpoint map.
if !isdefined(Main, :ExternalOPECacheCore)
    Base.include(Main, joinpath(@__DIR__, "external_ope_cache_core.jl"))
end
module N10CachedFGScientificAdapter

using TOML, Serialization, SHA, LinearAlgebra

# Share the worker's Main-level cache-core types.  A nested include would make
# nominally distinct CacheContract/ProjectedLeg types and break worker dispatch.
using ..ExternalOPECacheCore
include(joinpath(@__DIR__, "charged_fg_contractions.jl"))
using .ChargedFGContractions
# DQCP_PROJECT_ROOT is frozen in the deployment contract.  The relative
# fallback makes source tests/local development work without silently using a
# dirty checkout on cluster-example.
const DQCP_SOURCE_ROOT=get(ENV,"DQCP_SOURCE_ROOT",get(ENV,"DQCP_PROJECT_ROOT",normpath(joinpath(@__DIR__,"..","..",".."))))
const KPROJ_SOURCE=joinpath(DQCP_SOURCE_ROOT,"dqcp_k_projection","dqcp_k_projection.jl")
isfile(KPROJ_SOURCE) || error("missing dqcp_k_projection source under DQCP_SOURCE_ROOT")
include(KPROJ_SOURCE)

export inspect_locked_inputs, load_external_ope_adapter

const LOCKED = joinpath(@__DIR__, "n10_charged_fg_locked_inputs.toml")
const MICROSCOPIC_SOURCE = joinpath(@__DIR__, "n10_microscopic_operators.jl")
const MODEL = "so5_dqcp_sp4_half_filled"
const WEIGHT11_ROLES = Set(("F_source", "F_K_target", "V_source", "V_K_target"))
const ZERO_ROLES = Set(("zero_0_S_stress", "zero_0_S_stress_K_target", "phi00"))
const FULL_K2_MODES_SHA256 = "e390a26f6b360d3094fe8019b744e4231644a1a246f0efd90affe4037458277d"
const FROZEN_ROLE_ROWS = Dict(
    "vacuum" => (channel="n10_ch_0059", mode=1, source="zero_0_S_stress", raw=(1,3,25), re=(1.0,0.0,0.0), im=(0.0,0.0,0.0)),
    "S"       => (channel="n10_ch_0059", mode=2, source="zero_0_S_stress", raw=(1,3,25), re=(0.0,1.0,0.0), im=(0.0,0.0,0.0)),
    "stress"  => (channel="n10_ch_0060", mode=2, source="zero_0_S_stress", raw=(4,15,20,22), re=(1.0,0.0,0.0,0.0), im=(0.0,0.0,0.0,0.0)),
)

function canonical_term_hash(source_sha, definition, source_labels, target_labels)
    # A stable term identity is the immutable definition source hash plus the
    # named microscopic definition and exact endpoint labels, never repr(Op).
    return bytes2hex(sha256(join((source_sha, definition, join(source_labels, ","), join(target_labels, ",")), "|")))
end

sha(path::AbstractString) = sha256_file(path)
required(d, k) = haskey(d, k) ? d[k] : error("missing locked field $k")
bool(x) = x === true || x == "true"

function parse_locked_toml(path::AbstractString)
    return TOML.parse(read(path, String))
end

function locked_inputs(path::AbstractString=LOCKED)
    m = parse_locked_toml(path)
    required(m, "protocol_id") == "dqcp-vst-blind-comparison/v1" || error("wrong protocol")
    required(m, "model_id") == MODEL || error("wrong model")
    Int(required(m, "nm")) == 10 || error("adapter is N=10 only")
    return m
end

function require_hash(path, digest, what)
    isfile(path) || error("missing $what: $path")
    sha(path) == lowercase(String(digest)) || error("SHA256 mismatch for $what")
    return path
end
basis_contract_hash(nm, labels) = bytes2hex(sha256("model=$(MODEL)|nm=$(nm)|labels=$(String(labels))"))

"""Read the old compact JLS payload tied to an old weight11 state JLS."""
function validate_weight11(entry, cache_index)
    role = String(required(entry, "role")); role in WEIGHT11_ROLES || error("unexpected weight11 role $role")
    state_path = require_hash(String(required(entry, "state_path")), required(entry, "sha256"), role)
    row = only(filter(x -> String(x[:state_file]) == basename(state_path), cache_index))
    metadata_path = joinpath(String(row[:root]), String(row[:metadata_file]))
    require_hash(metadata_path, row[:metadata_sha256], "weight11 compact metadata $role")
    full = open(deserialize, state_path); compact = open(deserialize, metadata_path)
    # The locked TOML historically said 72.  Old weight11 payloads are exactly 50.
    getproperty(full, :nm) == 10 && getproperty(compact, :nm) == 10 || error("weight11 N mismatch")
    # The old serialized NamedTuple deliberately has no `state_count` field.
    # Its state-index ledger is the binding; do not invent a field while
    # validating it.  The TOML count prevents a truncated payload passing.
    length(getproperty(full, :levels)) == 50 && Int(required(entry, "state_count")) == 50 || error("weight11 must contain exactly 50 states")
    getproperty(compact, :ncv) == 110 && getproperty(compact, :h_nnz) > 0 || error("weight11 compact ncv/h_nnz contract failed")
    getproperty(full, :basis_dim) == getproperty(compact, :basis_dim) || error("weight11 basis mismatch")
    levels = getproperty(full, :levels)
    [getproperty(x, :state_index) for x in levels] == collect(1:50) || error("weight11 state-index identity failed")
    all(x -> length(getproperty(x, :state)) == getproperty(full, :basis_dim) &&
             isapprox(norm(getproperty(x, :state)), 1; atol=1e-8, rtol=0), levels) || error("weight11 state norm/basis failed")
    return (role=role, path=state_path, digest=String(entry["sha256"]), payload=full,
        compact=compact, basis_dim=getproperty(full, :basis_dim), labels=String(entry["labels"]),
        basis_hash=basis_contract_hash(10,entry["labels"]))
end

function validate_zero(entry)
    role = String(required(entry, "role")); role in ZERO_ROLES || error("unexpected zero role $role")
    path = require_hash(String(required(entry, "state_path")), required(entry, "sha256"), role)
    payload = open(deserialize, path)
    getproperty(payload, :nm) == 10 || error("zero cache N mismatch")
    # These are full-spectrum endpoint caches, not the legacy compact caches.
    expected_count = Int(required(entry, "state_count"))
    declared_count = hasproperty(payload, :state_count) ? Int(getproperty(payload, :state_count)) : length(getproperty(payload, :levels))
    declared_count == expected_count && length(getproperty(payload, :levels)) == expected_count ||
        error("zero endpoint state-count contract failed")
    all(x -> length(getproperty(x, :state)) == getproperty(payload, :basis_dim) &&
             isapprox(norm(getproperty(x, :state)), 1; atol=1e-8, rtol=0), getproperty(payload, :levels)) || error("zero state norm/basis failed")
    return (role=role, path=path, digest=String(entry["sha256"]), payload=payload,
        basis_dim=getproperty(payload, :basis_dim), labels=String(entry["labels"]),
        basis_hash=basis_contract_hash(10,entry["labels"]))
end

function retain_indices(cache, indices)
    p = cache.payload
    kept = Dict(i => (state=ComplexF64.(p.levels[i].state), state_index=i,
        energy=Float64(getproperty(p.levels[i], :energy)),
        ell=Int(getproperty(p.levels[i], :ell)), c2=Float64(getproperty(p.levels[i], :c2)),
        h_residual=Float64(getproperty(p.levels[i], :h_residual))) for i in indices)
    light = (nm=p.nm, basis_dim=p.basis_dim, sector=p.sector, state_count=length(p.levels), levels=kept)
    return (role=cache.role, path=cache.path, digest=cache.digest, payload=light, basis_dim=cache.basis_dim,
        labels=cache.labels,basis_hash=cache.basis_hash)
end

function parse_cache_index(path, digest)
    require_hash(path, digest, "projection cache index")
    lines = readlines(path); length(lines) == 12 || error("old cache index must have eleven sectors")
    names = Symbol.(split(first(lines), '\t'))
    rows = [NamedTuple{Tuple(names)}(Tuple(split(line, '\t'; keepempty=true))) for line in lines[2:end]]
    length(rows) == 11 || error("old cache index count")
    return rows
end

function signed_mode(artifact, channel::Symbol, mode_index::Int, source)
    hasproperty(artifact, :channels) && hasproperty(getproperty(artifact, :channels), channel) ||
        error("projection artifact lacks signed channel $channel")
    modes = getproperty(getproperty(artifact, :channels), channel)
    mode = only(filter(x -> getproperty(x, :mode_index) == mode_index, modes))
    coeff = ComplexF64.(getproperty(mode, :coefficients))
    all(isfinite ∘ real, coeff) && all(isfinite ∘ imag, coeff) || error("non-finite signed coefficients")
    abs(sum(abs2, coeff) - 1) <= 1e-10 || error("KK coefficient norm")
    indices = Int.(getproperty(mode, :raw_state_indices))
    length(indices) == length(coeff) && all(1 <= i <= source.payload.state_count for i in indices) || error("KK raw-state binding")
    raw = [ComplexF64.(source.payload.levels[i].state) for i in indices]
    state = sum((coeff[i] * raw[i] for i in eachindex(coeff)); init=zeros(ComplexF64, source.basis_dim))
    abs(norm(state) - 1) <= 1e-8 || error("materialized signed KK leg norm")
    return (mode=mode, coefficients=coeff, state=state, raw_indices=indices)
end

function k2_rows(path)
    lines = readlines(path); length(lines) > 1 || error("empty k2_modes")
    names = Symbol.(split(first(lines), ','))
    return [NamedTuple{Tuple(names)}(Tuple(split(x, ','; keepempty=true))) for x in lines[2:end] if !isempty(x)]
end
function projected_vvt_audit(lock)
    path=require_hash(String(required(lock,"projected_ope_audit")),String(required(lock,"projected_ope_audit_sha256")),"projected OPE audit")
    rows=k2_rows(path); length(rows)==1 || error("projected OPE audit must contain one N10 row")
    row=only(rows); hasproperty(row,:f_phi_phi_t_projected) || error("projected OPE audit lacks VVT")
    return parse(Float64,row.f_phi_phi_t_projected)
end
ints(x) = Tuple(parse.(Int, split(String(x), ';')))
floats(x) = Tuple(parse.(Float64, split(String(x), ';')))

function require_manifest_projection_role(lock, name, source, artifact, raw, re, coeff_im)
    entry = only(filter(x -> String(x["role"]) == name, lock["projection_roles"]))
    String(entry["source_cache_role"]) == source || error("projection role source changed: $name")
    String(entry["artifact"]) == artifact || error("projection role artifact changed: $name")
    ints(entry["raw_state_indices"]) == raw || error("projection role raw indices changed: $name")
    values = collect(ComplexF64.(floats(entry["coefficient_real"]) .+ im .* floats(entry["coefficient_imag"])))
    expected = collect(ComplexF64.(re .+ Base.im .* coeff_im))
    length(values) == length(expected) && norm(values-expected) <= 1e-12 || error("projection role signed coefficients changed: $name")
    Float64(entry["k2"]) == 0.0 && Float64(entry["energy_variance"]) == 0.0 || error("projection role K2/variance changed: $name")
    return entry
end

function projected_leg_from_row(name::String, row, source, expected)
    String(row.nm) == "10" && String(row.channel_id) == expected.channel && parse(Int,row.mode_index) == expected.mode || error("frozen role row mismatch: $name")
    ints(row.raw_state_indices) == expected.raw && floats(row.coefficient_real) == expected.re && floats(row.coefficient_imag) == expected.im || error("frozen signed coefficients changed: $name")
    coeff = collect(ComplexF64.(floats(row.coefficient_real) .+ im .* floats(row.coefficient_imag)))
    raw = [ComplexF64.(source.payload.levels[i].state) for i in expected.raw]
    return projected_leg(name, expected.channel * ":" * string(expected.mode), ["$(source.path)#$(i)" for i in expected.raw], raw, coeff, source.digest, source.basis_hash; k2=parse(Float64,row.k2), energy=parse(Float64,row.energy), energy_variance=parse(Float64,row.energy_variance))
end

function frozen_projected_roles(inspected, k2_path::AbstractString)
    require_hash(k2_path, FULL_K2_MODES_SHA256, "full-spectrum k2_modes")
    table = k2_rows(k2_path); result = Dict{String,ProjectedLeg}()
    for name in ("vacuum", "S", "stress")
        expected = FROZEN_ROLE_ROWS[name]; source = inspected.zero[expected.source]
        require_manifest_projection_role(inspected.lock, name, expected.source, "k2_modes", expected.raw, expected.re, expected.im)
        row = only(filter(r -> String(r.nm)=="10" && String(r.channel_id)==expected.channel && parse(Int,r.mode_index)==expected.mode, table))
        leg = projected_leg_from_row(name, row, source, expected)
        leg.k2 == 0.0 && leg.energy_variance == 0.0 || error("frozen primary role must have K2=variance=0: $name")
        result[name] = leg
    end
    tg_source = inspected.zero["zero_0_S_stress"]
    require_manifest_projection_role(inspected.lock, "T_G", "zero_0_S_stress",
        "raw_exact_quantum_number", (2,), (1.0,), (0.0,))
    tg_level = tg_source.payload.levels[2]
    tg_level.ell == 0 && abs(tg_level.c2-5.0) <= 1e-8 ||
        error("frozen N10 pair01 raw state 2 is not the ell=0, C2=5 tensor component")
    result["T_G"] = projected_leg("T_G", "zero_pair01:ell0:c2=5:raw2",
        ["$(tg_source.path)#2"], [tg_level.state], ComplexF64[1], tg_source.digest,
        tg_source.basis_hash; k2=0.0, energy=tg_level.energy, energy_variance=0.0)
    tf = signed_mode(inspected.artifact, :tensor, 1, inspected.old["F_source"])
    require_manifest_projection_role(inspected.lock, "T_F", "F_source", "projection_coefficients.jls", (1,5,13), (1.0,0.0,0.0), (0.0,0.0,0.0))
    # This is the old weight11-s1 tensor mode, independently matched to T_G.
    tf.mode.raw_state_indices == [1,5,13] && tf.coefficients == ComplexF64[1,0,0] || error("frozen T_F artifact row changed")
    result["T_F"] = projected_leg("T_F", "old_projection:tensor:1", ["$(inspected.old["F_source"].path)#$(i)" for i in tf.raw_indices],
        [ComplexF64.(inspected.old["F_source"].payload.levels[i].state) for i in tf.raw_indices], tf.coefficients,
        inspected.old["F_source"].digest, inspected.old["F_source"].basis_hash; k2=tf.mode.k2, energy=tf.mode.energy, energy_variance=tf.mode.energy_variance)
    abs(result["T_F"].energy-result["T_G"].energy) <= 3e-11 || error("frozen F/G tensor energies disagree")
    # The V leg is not selected by proximity: its sole allowed source is the
    # signed vector mode pinned in the immutable projection artifact.  The
    # separate Ry-flipped partner cache was independently hash-checked while
    # streaming inspection, but its states are deliberately not retained.
    vm = signed_mode(inspected.artifact, :vector, 1, inspected.old["V_source"])
    require_manifest_projection_role(inspected.lock, "V", "V_source", "projection_coefficients.jls", (1,3,14,29), (0.9999999999999991,0.0,0.0,0.0), (0.0,0.0,0.0,0.0))
    vm.mode.raw_state_indices == [1,3,14,29] || error("frozen V artifact row changed")
    isapprox(vm.coefficients, ComplexF64[1,0,0,0]; atol=1e-12, rtol=0) || error("frozen V signed coefficients changed")
    result["V"] = projected_leg("V", "old_projection:vector:1", ["$(inspected.old["V_source"].path)#$(i)" for i in vm.raw_indices],
        [ComplexF64.(inspected.old["V_source"].payload.levels[i].state) for i in vm.raw_indices], vm.coefficients,
        inspected.old["V_source"].digest, inspected.old["V_source"].basis_hash; k2=vm.mode.k2, energy=vm.mode.energy, energy_variance=vm.mode.energy_variance)
    result["V"].k2 == 0.0 && result["V"].energy_variance == 0.0 || error("frozen V role must have K2=variance=0")
    phi = inspected.zero["phi00"]
    require_manifest_projection_role(inspected.lock, "phi00", "phi00", "raw_cache_state", (1,), (1.0,), (0.0,))
    result["phi00"] = projected_leg("phi00", "zero_s13:raw:1", ["$(phi.path)#1"],
        [ComplexF64.(phi.payload.levels[1].state)], ComplexF64[1], phi.digest,
        phi.basis_hash; k2=0.0, energy=0.0, energy_variance=0.0)
    return result
end

"""Load the committed microscopic definitions by full source digest, then
rebuild the exact basis named in each serialized cache payload.  No numerical
observable or action is loaded from a bootstrap artifact."""
function bind_microscopic_source(manifest)
    path = String(get(manifest, "microscopic_source", MICROSCOPIC_SOURCE))
    abspath(path)==abspath(MICROSCOPIC_SOURCE) || error("microscopic source must be the deployed hash-bound production copy")
    digest = String(required(manifest, "microscopic_source_sha256"))
    require_hash(path, digest, "committed microscopic source")
    text = read(path, String)
    occursin("function vector_and_tensor_observables", text) ||
        error("committed microscopic source omitted required definitions")
    return (path=path, sha256=digest)
end

# Exact, copied microscopic definitions from the committed remaining-OPE
# source.  Keeping these in this module prevents include-scope ambiguity and
# makes the source digest above an explicit provenance binding.
function n10_sum_observables(coefficients, observables)
    length(coefficients) == length(observables) || error("observable coefficient count")
    out = coefficients[1] * observables[1]
    for i in 2:length(observables); out += coefficients[i] * observables[i]; end
    return StoreComps(out)
end
function n10_vector_and_tensor_observables(nm)
    vector_density = [GetDensityObs(nm, NF_DQCP, matrix) for matrix in SO5_GAMMAS]
    gamma_plus = real.((SO5_GAMMAS[4] - im * SO5_GAMMAS[3]) / sqrt(2))
    density_plus = GetDensityObs(nm, NF_DQCP, gamma_plus)
    density_zero = vector_density[2]
    q23 = (density_zero' * vector_density[3] + vector_density[3]' * density_zero) / 2
    q24 = (density_zero' * vector_density[4] + vector_density[4]' * density_zero) / 2
    tensor_f = StoreComps(q24 - im * q23)
    tensor_g = n10_sum_observables((-1.0,4.0,-1.0,-1.0,-1.0) ./ sqrt(20),
        Any[o' * o for o in vector_density])
    return (density_zero=density_zero, density_plus=density_plus, tensor_f=tensor_f, tensor_g=tensor_g)
end
function n10_full_singlet_candidates(spec)
    FuzzifiED.ObsNormRadSq = spec.nm
    density = GetDensityObs(spec.nm, spec.nf)
    pairing = GetPairingObs(spec.nm, spec.nf, spec.omega; mom_incr=false)
    return (names=["density_squared","symplectic_pair_squared"],
        observables=Any[StoreComps(density' * density), StoreComps(pairing' * pairing)])
end

"""Canonical normalized SO(5) tensor components for the F/G phase and
TTT trace-CG checks.  This is a definition-level convention, not a fitted
normalizer or a bootstrap input."""
function n10_tensor_component_matrices()
    q(i,j) = begin m=zeros(ComplexF64,5,5); m[i,j]=m[j,i]=inv(sqrt(2)); m end
    f = (q(2,4) - im*q(2,3)) / sqrt(2)
    g = Diagonal(ComplexF64[-1,4,-1,-1,-1] ./ sqrt(20))
    return (f=f, g=Matrix(g), fgf_trace=real(tr(f' * Matrix(g) * f)), ggg_trace=real(tr(Matrix(g)^3)))
end

function labels_tuple(payload)
    s = getproperty(payload, :sector)
    return s isa Tuple ? Int.(collect(s)) : Int.(collect(values(s)))
end

function basis_for_payload(payload)
    nm = getproperty(payload, :nm); labels = labels_tuple(payload)
    if length(labels) == 5
        b = Basis(Confs(4nm, [2nm,0,0,0], dqcp_qnd(nm)), labels, dqcp_qnf(nm))
    elseif length(labels) == 3
        b = Basis(Confs(4nm, [2nm,0,1,1], dqcp_qnd(nm)), labels, dqcp_qnf(nm)[[1,4,5]])
    else
        error("unrecognized frozen sector-label arity $(length(labels))")
    end
    b.dim == getproperty(payload, :basis_dim) || error("rebuilt basis/payload dimension mismatch")
    return b
end

"""Construct, rather than deserialize, the B00/B20, F and G actions.

The returned closures are exactly the microscopic density²/pairing² and
vector/tensor definitions from `so5_dqcp_remaining_ope.jl`.  Each closure is
typed by its source and target basis, so coincidental equal vector dimensions
cannot route an action to a wrong endpoint sector.
"""
function microscopic_actions(manifest, inspected, legs)
    source = bind_microscopic_source(manifest)
    nm = 10; spec = dqcp_model_spec(nm, 1.0, -0.9437)
    legacy_candidates = dqcp_local_generator_candidates(spec; include_gradient=false)
    microscopic = n10_vector_and_tensor_observables(nm)
    # This is the exact two-candidate branch of full_singlet_observables;
    # `dqcp_local_generator_candidates.components` are l=1 K terms, not B00/B20.
    singlet_defs = n10_full_singlet_candidates(spec)
    candidate_names = singlet_defs.names
    candidate_observables = singlet_defs.observables
    b0 = basis_for_payload(inspected.zero["zero_0_S_stress"].payload)
    bg = b0
    bf = basis_for_payload(inspected.old["F_source"].payload)
    bv = basis_for_payload(inspected.old["V_source"].payload)
    bphi00 = basis_for_payload(inspected.zero["phi00"].payload)
    b0.dim == length(legs["vacuum"].state) == length(legs["S"].state) == length(legs["stress"].state) || error("zero role basis dispatch")
    bg.dim == length(legs["T_G"].state) && bf.dim == length(legs["T_F"].state) || error("tensor role basis dispatch")
    b00_terms = [SimplifyTerms(GetComponent(obs, 0.0, 0.0)) for obs in candidate_observables]
    b20_terms = [SimplifyTerms(GetComponent(obs, 2.0, 0.0)) for obs in candidate_observables]
    b00 = [Operator(b0, x) for x in b00_terms]
    b20 = [Operator(b0, x) for x in b20_terms]
    # Scalar candidates preserve each endpoint's own charge/Cartan sector.
    diag_for = Dict("zero" => [Operator(b0, x) for x in b00_terms],
                    "F" => [Operator(bf, x) for x in b00_terms],
                    "G" => [Operator(bg, x) for x in b00_terms])
    fterms = SimplifyTerms(GetComponent(microscopic.tensor_f, 0.0, 0.0))
    fdterms = SimplifyTerms(GetComponent(microscopic.tensor_f', 0.0, 0.0))
    gterms = SimplifyTerms(GetComponent(microscopic.tensor_g, 0.0, 0.0))
    fforward = Operator(b0, bf, fterms; red_q=0)
    fbackward = Operator(bf, b0, fdterms; red_q=0)
    gforward = Operator(b0, gterms)
    gbackward = gforward
    g0 = gforward
    gg = gforward
    g_f = Operator(bf, gterms)
    # V is the same microscopic density component used to define the signed
    # vector artifact.  These two explicitly typed actions make its vacuum
    # normalization and VVT contraction auditable; no cached action map is
    # deserialized.  More V-channel endpoints are intentionally not guessed.
    vterms = SimplifyTerms(GetComponent(microscopic.density_plus, 0.0, 0.0))
    vdterms = SimplifyTerms(GetComponent(microscopic.density_plus', 0.0, 0.0))
    v0_to_v = Operator(b0, bv, vterms; red_q=0)
    vv_to_0 = Operator(bv, b0, vdterms; red_q=0)
    g_v = Operator(bv, gterms)
    nzero_terms = SimplifyTerms(GetComponent(microscopic.density_zero, 0.0, 0.0))
    tensor_to_v = Operator(bf, bv, nzero_terms; red_q=1)
    v_to_tensor = Operator(bv, bf, nzero_terms; red_q=1)
    v0_to_phi00 = Operator(b0, bphi00, vterms; red_q=0)
    # Reconstruct raw local-H coefficients by the committed integral matches;
    # global H has no L=2 vacuum-to-stress matrix element and is forbidden here.
    den = affine_operator_match(legacy_candidates.integrals[1], GetDenIntTerms(nm,4,[1.0]), b0; num_th=1, seed=20260901)
    # Match the pair candidate in unit-strength convention, then apply the
    # physical coupling below exactly once.  Supplying spec.v0 here and again
    # in raw_h_coefficients would square its magnitude and flip its intended
    # sign convention.
    pair = affine_operator_match(legacy_candidates.integrals[2], GetPairIntTerms(nm,4,[1.0],spec.omega), b0; num_th=1, seed=20260902)
    max(den.relative_residual, pair.relative_residual) <= 1e-8 ||
        error("N10 local DQCP integral matching failed: density=$(den.relative_residual), pair=$(pair.relative_residual)")
    raw_h_coefficients = [spec.u0 * den.scale, spec.v0 * pair.scale]
    return (source=source, candidate_names=candidate_names, b0=b0, bv=bv, bg=bg, b00=b00, b20=b20, diagonal=diag_for,
        fforward=fforward, fbackward=fbackward, gforward=gforward, gbackward=gbackward, g0=g0, gg=gg, g_f=g_f,
        v0_to_v=v0_to_v, vv_to_0=vv_to_0, g_v=g_v, tensor_to_v=tensor_to_v,
        v_to_tensor=v_to_tensor, v0_to_phi00=v0_to_phi00,
        raw_h_coefficients=raw_h_coefficients,
        term_hashes=Dict("B00_1"=>canonical_term_hash(source.sha256,"density_squared:L0",labels_tuple(inspected.zero["zero_0_S_stress"].payload),labels_tuple(inspected.zero["zero_0_S_stress"].payload)),
                         "B00_2"=>canonical_term_hash(source.sha256,"symplectic_pair_squared:L0",labels_tuple(inspected.zero["zero_0_S_stress"].payload),labels_tuple(inspected.zero["zero_0_S_stress"].payload)),
                         "B20_1"=>canonical_term_hash(source.sha256,"density_squared:L2",labels_tuple(inspected.zero["zero_0_S_stress"].payload),labels_tuple(inspected.zero["zero_0_S_stress"].payload)),
                         "B20_2"=>canonical_term_hash(source.sha256,"symplectic_pair_squared:L2",labels_tuple(inspected.zero["zero_0_S_stress"].payload),labels_tuple(inspected.zero["zero_0_S_stress"].payload)),
                         "F"=>canonical_term_hash(source.sha256,"tensor_f:L0",labels_tuple(inspected.zero["zero_0_S_stress"].payload),labels_tuple(inspected.old["F_source"].payload)),
                         "Fdagger"=>canonical_term_hash(source.sha256,"tensor_f_adjoint:L0",labels_tuple(inspected.old["F_source"].payload),labels_tuple(inspected.zero["zero_0_S_stress"].payload)),
                         "G"=>canonical_term_hash(source.sha256,"tensor_g:L0",labels_tuple(inspected.zero["zero_0_S_stress"].payload),labels_tuple(inspected.zero["zero_0_S_stress"].payload)),
                         "V"=>canonical_term_hash(source.sha256,"density_plus:L0",labels_tuple(inspected.zero["zero_0_S_stress"].payload),labels_tuple(inspected.old["V_source"].payload)),
                         "VVT"=>canonical_term_hash(source.sha256,"density_zero:L0:red_q=1",labels_tuple(inspected.old["F_source"].payload),labels_tuple(inspected.old["V_source"].payload)),
                         "FGF"=>canonical_term_hash(source.sha256,"tensor_g_on_tensor_f_sector:L0",labels_tuple(inspected.old["F_source"].payload),labels_tuple(inspected.old["F_source"].payload)),
                         "GGG"=>canonical_term_hash(source.sha256,"tensor_g:L0",labels_tuple(inspected.zero["zero_0_S_stress"].payload),labels_tuple(inspected.zero["zero_0_S_stress"].payload))))
end

"""Read every locked cache and signed artifact without building operators or writing output."""
function inspect_locked_inputs(; lock_path::AbstractString=LOCKED)
    m = locked_inputs(lock_path)
    index = parse_cache_index(String(m["projection_cache_index"]), String(m["projection_cache_index_sha256"]))
    artifact_path = require_hash(String(m["projection_artifact"]), String(m["projection_artifact_sha256"]), "projection artifact")
    artifact = open(deserialize, artifact_path)
    getproperty(artifact, :nm) == 10 || error("projection artifact N mismatch")
    getproperty(artifact, :phase_semantics) == "complex coefficients retained after one global materialization phase; signs are not squared" || error("projection phase semantics")
    old = Dict{String,Any}(); zero = Dict{String,Any}(); contracts=NamedTuple[]
    for entry in m["endpoint_caches"]
        role = String(entry["role"])
        if role in WEIGHT11_ROLES
            checked = validate_weight11(entry, index)
            push!(contracts,(path=checked.path,digest=checked.digest,basis_hash=checked.basis_hash))
            role == "F_source" && (old[role] = retain_indices(checked, (1,5,13)))
            role == "V_source" && (old[role] = retain_indices(checked, (1,3,14,29)))
            checked = nothing; GC.gc(false)
        elseif role in ZERO_ROLES
            checked = validate_zero(entry)
            push!(contracts,(path=checked.path,digest=checked.digest,basis_hash=checked.basis_hash))
            ids = role == "zero_0_S_stress" ? (1,2,3,4,15,20,22,25) : role == "phi00" ? (1,) : ()
            !isempty(ids) && (zero[role] = retain_indices(checked, ids))
            checked = nothing; GC.gc(false)
        else
            error("unregistered endpoint role $role")
        end
    end
    keys(old) == Set(("F_source", "V_source")) || error("missing retained signed old source role")
    keys(zero) == Set(("zero_0_S_stress", "phi00")) || error("missing retained full-spectrum role")
    return (lock=m, cache_index=index, artifact=artifact, old=old, zero=zero,
        contracts=contracts, projected_vvt=projected_vvt_audit(m))
end

"""Numerically replay the two-candidate isolation after a deterministic
change of microscopic candidate units.  This is a calculation on the action
images, not a self-declared Boolean gate."""
function rescaling_replay_error(response, actions, vacuum)
    base = isolate_primary_singlet(response)
    scale = [0.7, 1.3]
    replay = CandidateResponse(response.candidate_names,
        response.stress_amplitudes .* scale, response.singlet_amplitudes .* scale,
        response.action_norms .* abs.(scale), response.hamiltonian_stress_amplitude, 0.0)
    replay_iso = isolate_primary_singlet(replay)
    base_image = sum((base.coefficients[i] .* (actions.b00[i] * vacuum.state) for i in 1:2);
        init=zeros(ComplexF64, length(vacuum.state)))
    replay_image = sum((replay_iso.coefficients[i] * scale[i] .* (actions.b00[i] * vacuum.state) for i in 1:2);
        init=zeros(ComplexF64, length(vacuum.state)))
    return norm(base_image-replay_image) / max(norm(base_image), eps(Float64))
end

function candidate_response_from_actions(actions, vacuum, singlet, stress)
    hstress = sum(actions.raw_h_coefficients[i] * dot(stress.state, actions.b20[i] * vacuum.state) for i in 1:2)
    raw = CandidateResponse(actions.candidate_names,
        ComplexF64[dot(stress.state, op * vacuum.state) for op in actions.b20],
        ComplexF64[dot(singlet.state, op * vacuum.state) for op in actions.b00],
        [hypot(norm(op0 * vacuum.state), norm(op2 * vacuum.state)) for (op0,op2) in zip(actions.b00,actions.b20)],
        hstress, 0.0)
    replay = rescaling_replay_error(raw, actions, vacuum)
    return CandidateResponse(raw.candidate_names, raw.stress_amplitudes, raw.singlet_amplitudes,
        raw.action_norms, raw.hamiltonian_stress_amplitude, replay)
end

function rephase_leg(leg, phase)
    abs(abs(phase)-1)<=1e-10 || error("non-unit external-leg rephasing")
    return ProjectedLeg(leg.id,leg.sector_id,leg.raw_state_ids,phase .* leg.coefficients,
        phase .* leg.state,leg.cache_sha256,leg.basis_hash,leg.k2,leg.energy,leg.energy_variance)
end

"""Apply the frozen microscopic phase gauge: VVS and VVT positive, then tie
the two T components by their vacuum overlaps.  No continuum target enters."""
function canonicalize_external_phases(legs, actions)
    out=copy(legs); vacuum=out["vacuum"]
    av=dot(out["V"].state,actions.v0_to_v*vacuum.state); abs(av)>1e-14 || error("V phase pivot vanished")
    out["V"]=rephase_leg(out["V"],av/abs(av))
    ass=dot(out["V"].state,actions.v0_to_v*out["S"].state); abs(ass)>1e-14 || error("VVS phase pivot vanished")
    out["S"]=rephase_leg(out["S"],conj(ass)/abs(ass))
    avt=dot(out["V"].state,actions.tensor_to_v*out["T_F"].state); abs(avt)>1e-14 || error("VVT phase pivot vanished")
    out["T_F"]=rephase_leg(out["T_F"],conj(avt)/abs(avt))
    zf=dot(out["T_F"].state,actions.fforward*vacuum.state)
    zg=dot(out["T_G"].state,actions.gforward*vacuum.state)
    abs(zf)>1e-14 && abs(zg)>1e-14 || error("tensor phase pivot vanished")
    abs(abs(zf)-abs(zg))<=1e-8*max(abs(zf),abs(zg),1.0) || error("tensor component norm tie failed")
    out["T_G"]=rephase_leg(out["T_G"],conj(zf/zg))
    return out
end

"""Compute the F/G phase tie, SSS/STT action contractions, VVT normalizer,
and independent FGF/GGG TTT components before checking whether all forbidden
operator endpoint maps are present.  The returned values are never replaced
by a manifest number."""
function measured_primary_contractions(actions, legs, response, projected_vvt)
    isolated = isolate_primary_singlet(response)
    candidate_for(leg) = leg.id in ("vacuum", "S", "stress") ? actions.diagonal["zero"] :
        leg.id == "T_F" ? actions.diagonal["F"] : leg.id == "T_G" ? actions.diagonal["G"] : error("no scalar candidate endpoint for $(leg.id)")
    centered_value(leg) = begin
        ops = candidate_for(leg)
        value = sum(isolated.coefficients[i] * (dot(leg.state, ops[i] * leg.state) - dot(legs["vacuum"].state, actions.diagonal["zero"][i] * legs["vacuum"].state)) for i in 1:2)
        abs(imag(value)) <= 1e-8 * max(abs(value), 1.0) || error("centered $(leg.id) phase unresolved")
        real(value)
    end
    tie = fg_phase_tie(state -> actions.fforward * state, state -> actions.fbackward * state,
        state -> actions.gforward * state, legs["vacuum"], legs["T_F"], legs["T_G"])
    matrices = n10_tensor_component_matrices()
    matrices.fgf_trace != 0.0 && matrices.ggg_trace != 0.0 || error("canonical TTT trace CG vanished")
    fgf = state -> actions.g_f * state
    ggg = state -> actions.gg * state
    abs(imag(tie.f_overlap))<=1e-8*max(abs(tie.f_overlap),1.0) || error("tensor vacuum phase unresolved")
    zt=real(tie.f_overlap); abs(zt)>1e-14 || error("tensor vacuum normalizer vanished")
    ttt = ttt_fg_consistency(fgf, ggg, legs["T_F"], legs["T_G"], zt, matrices.fgf_trace, matrices.ggg_trace)
    zv = dot(legs["V"].state, actions.v0_to_v * legs["vacuum"].state)
    zv_back = dot(legs["vacuum"].state, actions.vv_to_0 * legs["V"].state)
    abs(zv) > 1e-14 || error("V vacuum normalizer vanished")
    abs(zv-conj(zv_back)) <= 1e-8*max(abs(zv),1.0) || error("V vacuum conjugacy failed")
    vvt = sqrt(2) * dot(legs["V"].state, actions.tensor_to_v * legs["T_F"].state) / zv
    vvt_back = sqrt(2) * dot(legs["T_F"].state, actions.v_to_tensor * legs["V"].state) / zv_back
    abs(vvt-conj(vvt_back)) <= 1e-8*max(abs(vvt),1.0) || error("VVT forward/backward conjugacy failed")
    abs(imag(vvt)) <= 1e-8 * max(abs(vvt),1.0) || error("VVT phase unresolved")
    abs(real(vvt)-projected_vvt) <= 1e-8*max(abs(projected_vvt),1.0) || error("VVT replay disagrees with hash-bound projected OPE audit")
    zf = dot(legs["T_F"].state, actions.fforward * legs["vacuum"].state)
    zg = dot(legs["T_G"].state, actions.gforward * legs["vacuum"].state)
    stt_perm_f = dot(legs["S"].state, actions.fbackward * legs["T_F"].state) / zf
    stt_perm_g = dot(legs["S"].state, actions.gbackward * legs["T_G"].state) / zg
    return (isolation=isolated, sss=centered_value(legs["S"]), stt_f=centered_value(legs["T_F"]),
        stt_g=centered_value(legs["T_G"]), stt_perm_f=stt_perm_f, stt_perm_g=stt_perm_g,
        fg_tie=tie, ttt=ttt, lambda_vvt=real(vvt), z_v=zv, z_t=zt)
end

"""Return parity-protected odd-V zeros and the one measured SST control.

V is particle-hole odd while S and T are particle-hole even, so a scalar with
an odd V count is exactly forbidden. Do not apply the allowed VVS/VVT maps to
these different channels and then demand a numerical zero. SST is the sole
non-structural control and is normalized by the projected T_G vacuum overlap.
"""
function measured_forbidden_controls(actions, legs, inspected)
    parity = "exact particle-hole parity: V is P-, S/T are P+; odd V count has no P-even scalar"
    structural(id, map) = (id=id, value=0.0 + 0im, normalized_solver_residual=0.0,
        operator_term_hash=actions.term_hashes["V"], source_leg_id=map, target_leg_id=map,
        operator_map="$map; $parity")
    z_tg = dot(legs["T_G"].state, actions.gforward * legs["vacuum"].state)
    abs(z_tg) > 1e-14 || error("T_G vacuum normalizer vanished for SST")
    sst = dot(legs["S"].state, actions.g0 * legs["S"].state) / z_tg
    s_source = inspected.zero["zero_0_S_stress"]
    s_residual = maximum(s_source.payload.levels[i].h_residual for i in (1,3,25))
    tg_residual = s_source.payload.levels[2].h_residual
    external_residual = max(s_residual, tg_residual)
    return [structural("lambda_VVV", "V,V,V"), structural("lambda_VSS", "V,S,S"),
        structural("lambda_VST", "V,S,T"), structural("lambda_VTT", "V,T,T"),
        (id="lambda_SST", value=sst, normalized_solver_residual=max(external_residual, eps(Float64)),
         operator_term_hash=actions.term_hashes["G"], source_leg_id="S", target_leg_id="S",
         operator_map="zero->zero tensor_g; normalized by ZT_G")]
end

function external_adapter(manifest, inspected, legs, actions, response, measured, forbidden)
    caches = inspected.contracts
    contract = CacheContract("dqcp-vst-blind-comparison/v1", MODEL, 10,
        String[x.path for x in caches], String[x.digest for x in caches], String[x.basis_hash for x in caches], actions.source.sha256)
    apply_for(candidate, leg) = begin
        table = leg.id in ("vacuum", "S", "stress") ? actions.diagonal["zero"] :
            leg.id == "T_F" ? actions.diagonal["F"] : leg.id == "T_G" ? actions.diagonal["G"] : error("unregistered candidate endpoint $(leg.id)")
        return state -> table[candidate] * state
    end
    vacuum_for(candidate, leg) = begin
        leg.id == "vacuum" || error("vacuum subtraction must use the one common vacuum leg")
        return dot(leg.state, actions.diagonal["zero"][candidate] * leg.state)
    end
    matrices = n10_tensor_component_matrices()
    fgf = state -> actions.g_f * state
    ggg = state -> actions.gg * state
    probes = ((channel_id="TTT_FGF", id="FGF_trace", operator_sha256=actions.term_hashes["FGF"],
                cg_convention="trace_Fdagger_G_F", apply=fgf, bra_index=1, ket_index=1,
                z_t=measured.z_t, trace_cg=matrices.fgf_trace),
              (channel_id="TTT_GGG", id="GGG_trace", operator_sha256=actions.term_hashes["GGG"],
                cg_convention="trace_G_cubed", apply=ggg, bra_index=2, ket_index=2,
                z_t=measured.z_t, trace_cg=matrices.ggg_trace))
    retained = Any[inspected.old["F_source"], inspected.old["V_source"], inspected.zero["zero_0_S_stress"], inspected.zero["phi00"]]
    max_residual = maximum(maximum(x.payload.levels[i].h_residual for i in keys(x.payload.levels)) for x in retained)
    checks = Dict("kk_projection" => all(abs(x.k2) <= 1e-10 && x.energy_variance <= 1e-10 for x in values(legs)),
        "complex_coefficients" => all(any(c -> !iszero(c), x.coefficients) for x in values(legs)),
        "state_norms" => all(abs(norm(x.state)-1) <= 1e-8 for x in values(legs)),
        "state_cutoff" => max_residual <= 5e-7,
        "component_permutations" => abs(measured.stt_f-measured.stt_g) <= 1e-8 && measured.ttt.relative_error <= 1e-8)
    forbidden_ledger = join(("$(x.id):$(x.source_leg_id)->$(x.target_leg_id):$(x.operator_term_hash):$(x.operator_map)" for x in forbidden), ";")
    for key in ("__manifest_sha256","source_commit","source_tree_sha256","operator_contract_sha256","result_root","solver")
        haskey(manifest,key) || error("task manifest lacks provenance field $key")
    end
    solver=manifest["solver"]
    Set(keys(solver))==Set(("nstates","eig_tol","ncv","threads")) || error("task solver provenance schema changed")
    provenance = "{\"protocol_id\":\"dqcp-vst-blind-comparison/v1\",\"nm\":10," *
        "\"manifest_sha256\":\"$(manifest["__manifest_sha256"])\",\"source_commit\":\"$(manifest["source_commit"])\"," *
        "\"source_tree_sha256\":\"$(manifest["source_tree_sha256"])\",\"operator_contract_sha256\":\"$(manifest["operator_contract_sha256"])\"," *
        "\"result_root\":\"$(manifest["result_root"])\",\"solver\":{\"nstates\":$(solver["nstates"]),\"eig_tol\":$(solver["eig_tol"]),\"ncv\":$(solver["ncv"]),\"threads\":$(solver["threads"])}," *
        "\"projection_thresholds\":[0.2,0.25,0.3],\"source_sha256\":\"$(actions.source.sha256)\"," *
        "\"operator_term_hashes\":\"$(join(sort(collect(values(actions.term_hashes))), ";"))\"," *
        "\"forbidden_operator_ledger\":\"$(forbidden_ledger)\"}"
    projection_contract_sha256=bytes2hex(sha256(join((String(inspected.lock["projection_artifact_sha256"]),FULL_K2_MODES_SHA256),"|")))
    l0_applies=Tuple(state -> actions.b00[i] * state for i in 1:2)
    l2_applies=Tuple(state -> actions.b20[i] * state for i in 1:2)
    return (contract=contract, vacuum=legs["vacuum"], singlet=legs["S"], stress=legs["stress"], vector=legs["V"], tensor_legs=(legs["T_F"],legs["T_G"]),
        candidate_response=response, singlet_candidate_apply_for_leg=apply_for,
        singlet_candidate_vacuum_expectation_for_leg=vacuum_for,
        candidate_l0_applies=l0_applies, candidate_l2_applies=l2_applies,
        hamiltonian_candidate_coefficients=actions.raw_h_coefficients, tensor_probe_applies=probes,
        lambda_vvt=measured.lambda_vvt, stt_permutation_values=(measured.stt_perm_f,measured.stt_perm_g),
        forbidden_values=forbidden, checks=checks, projection_contract_sha256=projection_contract_sha256,
        provenance_json=provenance)
end

"""External-worker entry point.  It will only proceed after all five named
legs and every microscopic F/G operator action are manifest-bound.  No number
is supplied by the manifest: all contractions are computed from these actions.
"""
function load_external_ope_adapter(manifest)
    inspected = inspect_locked_inputs(lock_path=String(get(manifest, "locked_inputs", LOCKED)))
    get(manifest, "selection_rule", inspected.lock["selection_rule"]) == inspected.lock["selection_rule"] || error("selection rule override forbidden")
    haskey(manifest, "k2_modes_path") || error("BLOCKED_K2_MODES_PATH: hash-bound full k2_modes path is required")
    legs = frozen_projected_roles(inspected, String(manifest["k2_modes_path"]))
    actions = microscopic_actions(manifest, inspected, legs)
    legs = canonicalize_external_phases(legs,actions)
    vacuum, singlet, stress = legs["vacuum"], legs["S"], legs["stress"]
    response = candidate_response_from_actions(actions, vacuum, singlet, stress)
    measured = measured_primary_contractions(actions, legs, response, inspected.projected_vvt)
    forbidden = measured_forbidden_controls(actions, legs, inspected)
    return external_adapter(manifest, inspected, legs, actions, response, measured, forbidden)
end

end # module

# The generic cache worker includes adapter files into Main.  Re-export the
# module entry point explicitly instead of relying on a CLI-only `using`.
const load_external_ope_adapter = N10CachedFGScientificAdapter.load_external_ope_adapter

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    using .N10CachedFGScientificAdapter
    length(ARGS) == 1 && ARGS[1] == "--inspect" || error("usage: $(@__FILE__) --inspect")
    x = inspect_locked_inputs()
    println("PASS N=10 cache-only preflight old_weight11=50+50 full_zero_pair01=72")
    println("ROLE_BINDINGS: vacuum=0059/1 S=0059/2 stress=0060/2 T_G=pair01:raw2:ell0:C2=5 T_F=artifact:tensor/1")
    println("INSPECT_ONLY: cache hashes/schema/compact metadata checked; no output or bootstrap input read")
end
