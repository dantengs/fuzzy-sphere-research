#!/usr/bin/env julia

# Dependency-light fail-closed contracts for the finite saved-window DQCP KK run.
using LinearAlgebra
using SHA

const FULL_KK_SCHEMA_20260905_V1 = "dqcp-full-spectrum-kk/v1"
const FULL_KK_PLAN_SCHEMA_20260905_V1 = "dqcp-full-spectrum-kk-plan/v1"
const FULL_KK_MODEL_20260905_V1 = "so5_dqcp_sp4_half_filled"
const FULL_KK_THRESHOLDS_20260905_V1 = (0.1, 0.25, 0.5)
const FULL_KK_HERMITICITY_LIMIT_20260905_V1 = 1e-10
const FULL_KK_ABS_H_RESIDUAL_LIMIT_20260905_V1 = 5e-7
const FULL_KK_SYMMETRY_RESIDUAL_LIMIT_20260905_V1 = 5e-7
const FULL_KK_STATE_ORTHOGONALITY_LIMIT_20260905_V1 = 1e-8

function full_kk_we_weight_20260905_v1(spin::Integer, target_spin::Integer)
    target_spin == spin + 1 && return (2spin + 3) / (spin + 1)
    target_spin == spin - 1 && spin > 0 && return (2spin - 1) / spin
    error("rank-one q=0 tensor target must be spin +/- 1")
end

function full_kk_sha256_20260905_v1(path::AbstractString)
    isfile(path) && !islink(path) || error("invalid hash input: $path")
    return open(path, "r") do io
        bytes2hex(sha256(io))
    end
end

function full_kk_lowdin_orthonormalize_20260905_v1(states::AbstractMatrix)
    gram = Hermitian(adjoint(states) * states)
    decomposition = eigen(gram)
    all(isfinite, decomposition.values) || error("nonfinite state Gram spectrum")
    minimum(decomposition.values) > 1e-8 || error("linearly dependent eigensolver states")
    before = maximum(abs.(Matrix(gram) - I))
    inverse_sqrt = decomposition.vectors *
        Diagonal(inv.(sqrt.(decomposition.values))) * adjoint(decomposition.vectors)
    orthonormal = states * inverse_sqrt
    after = maximum(abs.(adjoint(orthonormal) * orthonormal - I))
    after <= FULL_KK_STATE_ORTHOGONALITY_LIMIT_20260905_V1 ||
        error("Löwdin orthonormalization failed: post-Gram error=$after")
    return orthonormal, before, after
end

function full_kk_value_blocks_20260905_v1(values, tolerance)
    tolerance > 0 || error("block tolerance must be positive")
    isempty(values) && return UnitRange{Int}[]
    issorted(values) || error("block values must be sorted")
    blocks=UnitRange{Int}[]
    first_index=1
    for index in 2:length(values)
        if values[index]-values[first_index] > tolerance
            push!(blocks,first_index:index-1)
            first_index=index
        end
    end
    push!(blocks,first_index:length(values))
    return blocks
end

full_kk_bool_20260905_v1(raw) = lowercase(string(raw)) == "true"

function full_kk_check_thresholds_20260905_v1(values, counts)
    all(isfinite, values) || error("nonfinite K2 spectrum")
    minimum(values; init=0.0) >= -1e-10 || error("negative K2 eigenvalue")
    expected = ntuple(i -> count(value -> value <= FULL_KK_THRESHOLDS_20260905_V1[i] + 1e-12,
                                 values), 3)
    Tuple(counts) == expected || error("threshold counts do not match K2 spectrum")
    counts[1] <= counts[2] <= counts[3] || error("threshold counts are not monotone")
    return true
end

function full_kk_evidence_20260905_v1(weights, raw_k2, counts;
        cutoff_closed, hermiticity_error)
    all(isfinite, weights) && isfinite(raw_k2) && isfinite(hermiticity_error) ||
        error("nonfinite KK evidence")
    all(value -> -1e-10 <= value <= 1 + 1e-10, weights) || error("invalid projector weight")
    weights[1] <= weights[2] + 1e-10 <= weights[3] + 2e-10 ||
        error("projector weights are not monotone")
    counts[1] <= counts[2] <= counts[3] || error("counts are not monotone")
    hermiticity_error <= FULL_KK_HERMITICITY_LIMIT_20260905_V1 ||
        error("K2 Hermiticity gate failed")
    cutoff_closed || return (classification="K_inconclusive_cutoff_open", confidence="low",
                              cutoff_sensitive=true)
    spread = maximum(weights) - minimum(weights)
    sensitive = spread > 0.1 || !(counts[1] == counts[2] == counts[3])
    sensitive && return (classification="K_threshold_sensitive_or_mixed", confidence="low",
                         cutoff_sensitive=true)
    weights[2] >= 0.8 && return (classification="K_primary_subspace_supported",
                                confidence="high", cutoff_sensitive=false)
    weights[2] <= 0.2 && raw_k2 > 0.25 && return (
        classification="K_descendant_dominated", confidence="high", cutoff_sensitive=false)
    return (classification="K_mixed", confidence="low", cutoff_sensitive=false)
end

function full_kk_validate_cache_identity_20260905_v1(payload, nm, labels, basis_dim, expected_v0)
    hasproperty(payload,:schema_version) && payload.schema_version == 1 || error("cache schema mismatch")
    hasproperty(payload, :nm) && payload.nm == nm || error("cache N mismatch")
    hasproperty(payload, :model_id) && payload.model_id == FULL_KK_MODEL_20260905_V1 ||
        error("cache model mismatch")
    hasproperty(payload,:cache_kind) && payload.cache_kind in ("zero","zero_generalized") ||
        error("cache kind mismatch")
    payload.nf == 4 && payload.ne == 2nm || error("cache flavour/filling mismatch")
    payload.u0 == 1.0 && payload.v0 == expected_v0 || error("cache Hamiltonian mismatch")
    hasproperty(payload, :sector) || error("cache sector labels missing")
    Tuple(values(payload.sector)) == labels || error("cache sector labels mismatch")
    payload.basis_dim == basis_dim || error("cache basis dimension mismatch")
    isempty(payload.levels) && error("empty cache")
    payload.state_count == length(payload.levels) || error("cache state_count mismatch")
    indices = [hasproperty(level, :state_index) ? level.state_index : level.index
               for level in payload.levels]
    sort(indices) == collect(1:length(indices)) && length(unique(indices)) == length(indices) ||
        error("cache state indices are not unique contiguous 1:n")
    all(level -> isfinite(level.energy) && isfinite(level.l2) && isfinite(level.c2) &&
        isfinite(level.h_residual) && level.h_residual <= FULL_KK_ABS_H_RESIDUAL_LIMIT_20260905_V1 &&
        isfinite(level.l2_residual) && level.l2_residual <= FULL_KK_SYMMETRY_RESIDUAL_LIMIT_20260905_V1 &&
        isfinite(level.c2_residual) && level.c2_residual <= FULL_KK_SYMMETRY_RESIDUAL_LIMIT_20260905_V1 &&
        length(level.state) == basis_dim && all(isfinite,level.state) && abs(norm(level.state) - 1) <= 1e-8,
        payload.levels) || error("cache numerical gate failed")
    issorted(level.energy for level in payload.levels) || error("zero cache energies are not sorted")
    hmax=maximum(level.h_residual for level in payload.levels)
    l2max=maximum(level.l2_residual for level in payload.levels)
    c2max=maximum(level.c2_residual for level in payload.levels)
    normmax=maximum(abs(norm(level.state)-1) for level in payload.levels)
    for (name,value) in ((:max_h_residual,hmax),(:max_l2_residual,l2max),
                         (:max_c2_residual,c2max),(:max_state_norm_error,normmax))
        hasproperty(payload,name) && isapprox(getproperty(payload,name),value;atol=1e-14,rtol=1e-10) ||
            error("cache aggregate $(name) mismatch")
    end
    state_matrix=reduce(hcat,(level.state for level in payload.levels))
    gram=state_matrix'*state_matrix
    identity=Matrix{eltype(gram)}(I,size(gram,1),size(gram,2))
    orthogonality_error=maximum(abs.(gram-identity))
    orthogonality_error <= FULL_KK_STATE_ORTHOGONALITY_LIMIT_20260905_V1 ||
        error("cache state orthogonality gate failed")
    return (max_h_residual=hmax,max_l2_residual=l2max,max_c2_residual=c2max,
            max_state_norm_error=normmax,orthogonality_error=orthogonality_error)
end
