module ExternalOPECacheCore

"""Pure, cache-facing primitives for the locked blind V-S-T OPE protocol.

This module intentionally knows neither bootstrap files nor target values.  A
FuzzifiED adapter owns basis reconstruction and sparse operator application;
this module owns complex KK contractions, normalization, fail-closed gates,
and deterministic records.  It is consequently testable without a large ED
cache and prevents an `abs2`-only K2 artifact from being used as an OPE input.
"""

using LinearAlgebra
using SHA
using Dates

export CacheContract, ProjectedLeg, CandidateResponse, IsolatedSinglet,
       sha256_file, require_cache_contract, projected_leg, contract_projected,
       isolate_primary_singlet, centered_diagonal, ttt_conventions,
       stt_cartesian_basis, trace_cg, isometric_cg, write_create_only,
       normalized_forbidden_ok, COMMON_PHASE_TOL, PROJECTION_TOL

const COMMON_PHASE_TOL = 1e-8
const PROJECTION_TOL = 1e-10

struct CacheContract
    protocol_id::String
    model_id::String
    nm::Int
    cache_paths::Vector{String}
    cache_sha256::Vector{String}
    basis_hashes::Vector{String}
    source_hash::String
end

"""A normalized KK-projected state, retaining signed complex coefficients."""
struct ProjectedLeg
    id::String
    sector_id::String
    raw_state_ids::Vector{String}
    coefficients::Vector{ComplexF64}
    state::Vector{ComplexF64}
    cache_sha256::String
    basis_hash::String
    k2::Float64
    energy::Float64
    energy_variance::Float64
end

struct CandidateResponse
    candidate_names::Vector{String}
    stress_amplitudes::Vector{ComplexF64}
    singlet_amplitudes::Vector{ComplexF64}
    action_norms::Vector{Float64}
    hamiltonian_stress_amplitude::ComplexF64
    rescaling_replay_error::Float64
end

struct IsolatedSinglet
    coefficients::Vector{Float64}
    normalized_condition::Float64
    stress_residual::Float64
    singlet_overlap::Float64
    status::String
end

function sha256_file(path::AbstractString)
    context = SHA2_256_CTX()
    open(path, "r") do stream
        while !eof(stream)
            update!(context, read(stream, UInt8, 1024 * 1024))
        end
    end
    return bytes2hex(digest!(context))
end

function require_cache_contract(contract::CacheContract)
    length(contract.cache_paths) == length(contract.cache_sha256) || error("cache path/hash count mismatch")
    length(contract.cache_paths) == length(contract.basis_hashes) || error("cache path/basis-hash count mismatch")
    contract.protocol_id == "dqcp-vst-blind-comparison/v1" || error("wrong blind protocol")
    contract.model_id == "so5_dqcp_sp4_half_filled" || error("wrong model scope")
    for index in eachindex(contract.cache_paths)
        isfile(contract.cache_paths[index]) || error("required cache missing: $(contract.cache_paths[index])")
        sha256_file(contract.cache_paths[index]) == lowercase(contract.cache_sha256[index]) ||
            error("cache SHA256 mismatch: $(contract.cache_paths[index])")
        isempty(contract.basis_hashes[index]) && error("missing basis hash")
    end
    isempty(contract.source_hash) && error("missing immutable source hash")
    return true
end

function projected_leg(id::AbstractString, sector_id::AbstractString,
        raw_state_ids::Vector{String}, raw_states::Vector{<:AbstractVector},
        coefficients::AbstractVector{<:Complex}, cache_sha256::AbstractString,
        basis_hash::AbstractString; k2::Real, energy::Real, energy_variance::Real)
    length(raw_states) == length(coefficients) == length(raw_state_ids) || error("raw state/coefficient mismatch")
    isempty(raw_states) && error("empty projected leg")
    isempty(cache_sha256) && error("projection cache hash absent")
    isempty(basis_hash) && error("projection basis hash absent")
    any(!isfinite(real(c)) || !isfinite(imag(c)) for c in coefficients) && error("non-finite complex coefficient")
    state = zeros(ComplexF64, length(raw_states[1]))
    for (raw, coeff) in zip(raw_states, coefficients)
        length(raw) == length(state) || error("raw-state basis dimension mismatch")
        state .+= ComplexF64(coeff) .* raw
    end
    coefficient_norm = sum(abs2, coefficients)
    abs(coefficient_norm - 1) <= PROJECTION_TOL || error("KK coefficient norm failed: $coefficient_norm")
    state_norm = real(dot(state, state))
    abs(state_norm - 1) <= 1e-8 || error("materialized KK state norm failed: $state_norm")
    return ProjectedLeg(String(id), String(sector_id), raw_state_ids, ComplexF64.(coefficients), state,
        String(cache_sha256), String(basis_hash), Float64(k2), Float64(energy), Float64(energy_variance))
end

"""Stream a sparse/dense adapter operator over a complex projected ket."""
function contract_projected(apply_operator::Function, bra::ProjectedLeg, ket::ProjectedLeg)
    image = apply_operator(ket.state)
    length(image) == length(bra.state) || error("operator endpoint dimension mismatch")
    value = dot(bra.state, image)
    isfinite(real(value)) && isfinite(imag(value)) || error("non-finite projected contraction")
    return value
end

function _phase_aligned_real(values::Vector{ComplexF64}, label::String)
    pivot = findfirst(x -> abs(x) > 1e-14, values)
    pivot === nothing && error("$label has no nonzero reference amplitude")
    phase = conj(values[pivot]) / abs(values[pivot])
    aligned = phase .* values
    leakage = norm(imag.(aligned)) / max(norm(aligned), eps(Float64))
    leakage <= COMMON_PHASE_TOL || error("$label lacks a common real phase: $leakage")
    return real.(aligned), phase, leakage
end

"""Stress-null two-candidate S isolation, invariant under candidate rescaling.

`action_norms[a]` is sqrt(||B_a^00|0>||^2+||B_a^20|0>||^2).  It is required
to make the condition diagnostic insensitive to changing the microscopic
normalization of either candidate.
"""
function isolate_primary_singlet(response::CandidateResponse; condition_max::Real=1e5,
        tolerance::Real=COMMON_PHASE_TOL)
    length(response.candidate_names) == 2 || error("locked v1 protocol requires exactly two S candidates")
    all(>(0.0), response.action_norms) || error("non-positive candidate action norm")
    abs(response.hamiltonian_stress_amplitude) > tolerance || error("Hamiltonian-direction stress response vanished")
    response.rescaling_replay_error <= tolerance || error("candidate-rescaling replay failed")
    stress, _, stress_imag = _phase_aligned_real(response.stress_amplitudes, "stress response")
    singlet, _, singlet_imag = _phase_aligned_real(response.singlet_amplitudes, "singlet response")
    max(stress_imag, singlet_imag) <= tolerance || error("candidate response imaginary leakage")
    R = [stress[1] stress[2]; singlet[1] singlet[2]]
    scaled = R * Diagonal(1.0 ./ response.action_norms)
    row_norms = [norm(scaled[i, :]) for i in 1:2]
    all(>(0.0), row_norms) || error("zero normalized response row")
    condition = cond(Diagonal(1.0 ./ row_norms) * scaled)
    condition <= condition_max || error("singlet isolation condition failed: $condition")
    beta = R \ [0.0, 1.0]
    stress_residual = abs(dot(stress, beta)) / max(norm(stress) * norm(beta), eps(Float64))
    stress_residual <= tolerance || error("stress-null residual failed: $stress_residual")
    abs(dot(singlet, beta) - 1.0) <= tolerance || error("S normalization failed")
    # The physical operator remains Hermitian: beta was formed after a common
    # phase check and must be real.  Do not admit a complex rescue.
    all(isfinite, beta) || error("non-finite isolation coefficients")
    return IsolatedSinglet(collect(beta), condition, stress_residual, dot(singlet, beta), "PASS")
end

function centered_diagonal(apply_operator::Function, state::ProjectedLeg, vacuum::ProjectedLeg;
        tolerance::Real=COMMON_PHASE_TOL)
    value = contract_projected(apply_operator, state, state) - contract_projected(apply_operator, vacuum, vacuum)
    abs(imag(value)) / max(abs(value), eps(Float64)) <= tolerance || error("centered diagonal has unresolved imaginary part")
    return real(value)
end

function stt_cartesian_basis(n::Int=5)
    n >= 2 || error("SO(n) needs n >= 2")
    result = Matrix{Float64}[]
    for a in 1:n-1, b in a+1:n
        m = zeros(n, n); m[a,b] = m[b,a] = inv(sqrt(2)); push!(result, m)
    end
    for k in 1:n-1
        m = zeros(n, n); z = sqrt(k*(k+1))
        for index in 1:k
            m[index,index] = inv(z)
        end
        m[k+1,k+1] = -k/z; push!(result, m)
    end
    return result
end

trace_cg(a::AbstractMatrix, b::AbstractMatrix, c::AbstractMatrix) = real(tr(a*b*c))
isometric_cg(a::AbstractMatrix, b::AbstractMatrix, c::AbstractMatrix) = sqrt(20/27) * trace_cg(a,b,c)

function ttt_conventions(component_amplitude::Complex, z_t::Real, trace_component::Real)
    abs(z_t) > 1e-14 || error("tensor vacuum normalizer vanished")
    abs(trace_component) > 1e-14 || error("TTT trace CG component vanished")
    normalized = component_amplitude / (z_t * trace_component)
    abs(imag(normalized)) / max(abs(normalized), eps(Float64)) <= COMMON_PHASE_TOL || error("TTT component has unresolved imaginary part")
    trace_value = real(normalized)
    iso_value = sqrt(27/20) * trace_value
    return (trace=trace_value, isometric=iso_value, trace_square=trace_value^2,
        isometric_square=iso_value^2, isometric_scale=sqrt(20/27))
end

function normalized_forbidden_ok(value::Complex, normalized_solver_residual::Real)
    isfinite(real(value)) && isfinite(imag(value)) || return false
    return abs(value) <= max(1e-10, 10 * normalized_solver_residual)
end

function write_create_only(root::AbstractString, files::Dict{String,String}; provenance::String="")
    ispath(root) && error("create-only output exists: $root")
    staging = root * ".staging." * string(getpid())
    ispath(staging) && error("staging collision: $staging")
    mkpath(staging)
    try
        output_files=copy(files)
        ready=get(output_files,"SHARD_READY","PASS\n")
        ready=="PASS\n" || error("SHARD_READY content must be PASS")
        pop!(output_files,"SHARD_READY",nothing)
        # Provenance is a producer artifact and must be covered by the same
        # receipt as every numerical CSV; writing it after SHA256SUMS made an
        # otherwise valid shard unverifiable by an independent validator.
        isempty(provenance) || (output_files["provenance.json"] = provenance * "\n")
        for (name, body) in output_files
            occursin("..", name) && error("path traversal in output name")
            path = joinpath(staging, name); mkpath(dirname(path)); write(path, body)
        end
        receipt = join(["$name,$(sha256_file(joinpath(staging,name)))" for name in sort(collect(keys(output_files)))], "\n")
        write(joinpath(staging, "SHA256SUMS"), receipt * "\n")
        write(joinpath(staging,"SHARD_READY"),ready)
        mv(staging, root)
    catch
        ispath(staging) && rm(staging; recursive=true, force=true)
        rethrow()
    end
    return root
end

end # module
