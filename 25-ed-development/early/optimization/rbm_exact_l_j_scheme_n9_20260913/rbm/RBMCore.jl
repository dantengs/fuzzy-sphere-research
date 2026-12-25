module RBMCore

using LinearAlgebra
using Statistics

export ReducedAffineModel, append_orthonormal_block, build_reduced_model,
       direct_residuals, online_timing, orthogonality_diagnostics,
       principal_subspace_fidelity, ritz

"""Orthonormal reduced basis plus affine projected and residual-Gram blocks."""
struct ReducedAffineModel
    Q::Matrix{Float64}
    W0::Matrix{Float64}
    W1::Matrix{Float64}
    A0::Matrix{Float64}
    A1::Matrix{Float64}
    C00::Matrix{Float64}
    C01::Matrix{Float64}
    C10::Matrix{Float64}
    C11::Matrix{Float64}
end

symmetrize(A) = (A + A') / 2

"""
Append columns using twice-reorthogonalized modified Gram--Schmidt.

`drop_tol` is relative to the incoming column norm. Redundant snapshot
directions are expected in eigenvector continuation and are reported rather
than retained in an ill-conditioned generalized eigenproblem.
"""
function append_orthonormal_block(
    Q::Matrix{Float64}, block::AbstractMatrix{<:Real}; drop_tol=1e-10,
)
    size(Q, 1) == size(block, 1) || error("basis/snapshot row mismatch")
    accepted = Bool[]
    relative_innovations = Float64[]
    out = Q
    for column in eachcol(block)
        v = Float64.(column)
        initial_norm = norm(v)
        isfinite(initial_norm) && initial_norm > 0 || error("invalid snapshot norm")
        if size(out, 2) > 0
            v .-= out * (out' * v)
            v .-= out * (out' * v)
        end
        innovation = norm(v) / initial_norm
        isfinite(innovation) || error("non-finite snapshot innovation")
        push!(relative_innovations, innovation)
        keep = innovation > drop_tol
        push!(accepted, keep)
        if keep
            v ./= norm(v)
            out = hcat(out, v)
        end
    end
    return out, accepted, relative_innovations
end

function orthogonality_diagnostics(Q::Matrix{Float64})
    size(Q, 2) > 0 || error("empty reduced basis")
    gram = symmetrize(Q' * Q)
    values = eigvals(Symmetric(gram))
    all(isfinite, values) || error("non-finite reduced overlap spectrum")
    lambda_min = minimum(values)
    lambda_max = maximum(values)
    condition = lambda_min > 0 ? lambda_max / lambda_min : Inf
    return (
        error_inf=opnorm(gram - I, Inf),
        lambda_min=lambda_min,
        lambda_max=lambda_max,
        condition=condition,
    )
end

"""
Build the small projected pencil and cancellation-safe residual certificate.

`apply0` and `apply1` are full-space actions of H0 and H1. The complement
form avoids the subtractive cancellation in Q'H^2Q-(Q'HQ)^2.
"""
function build_reduced_model(apply0, apply1, Q::Matrix{Float64})
    size(Q, 2) > 0 || error("cannot build an empty reduced model")
    W0 = Matrix{Float64}(apply0(Q))
    W1 = Matrix{Float64}(apply1(Q))
    size(W0) == size(Q) == size(W1) || error("affine action shape mismatch")
    all(isfinite, W0) && all(isfinite, W1) || error("non-finite affine action")
    A0 = symmetrize(Q' * W0)
    A1 = symmetrize(Q' * W1)
    R0 = W0 - Q * A0
    R1 = W1 - Q * A1
    return ReducedAffineModel(
        Q, W0, W1, A0, A1,
        symmetrize(R0' * R0), R0' * R1, R1' * R0,
        symmetrize(R1' * R1),
    )
end

"""Return ordered Ritz pairs and absolute/normalized residual certificates."""
function ritz(model::ReducedAffineModel, coupling::Real, nstates::Integer)
    rank = size(model.Q, 2)
    1 <= nstates <= rank || error("requested $nstates Ritz states from rank $rank")
    decomposition = eigen(Symmetric(model.A0 + coupling * model.A1))
    energies = decomposition.values[1:nstates]
    coefficients = decomposition.vectors[:, 1:nstates]
    gram = symmetrize(
        model.C00 + coupling * (model.C01 + model.C10) + coupling^2 * model.C11,
    )
    residual_squared = [real(dot(y, gram * y)) for y in eachcol(coefficients)]
    # Roundoff can make a mathematically non-negative quadratic form tiny and
    # negative. A materially negative value indicates a broken certificate.
    floor_scale = max(opnorm(gram, Inf), 1.0)
    minimum(residual_squared) >= -1e-12 * floor_scale || error(
        "residual Gram matrix is materially indefinite",
    )
    absolute = sqrt.(max.(residual_squared, 0.0))
    normalized = absolute ./ max.(sqrt.(energies .^ 2 .+ absolute .^ 2), abs.(energies), 1.0)
    all(isfinite, energies) && all(isfinite, absolute) && all(isfinite, normalized) ||
        error("non-finite reduced eigensystem")
    return (
        energies=energies,
        coefficients=coefficients,
        states=model.Q * coefficients,
        residual_absolute=absolute,
        residual_normalized=normalized,
    )
end

"""Compute direct full-space Ritz residuals for certificate cross-checking."""
function direct_residuals(apply, energies, states)
    image = Matrix{Float64}(apply(states))
    residual_absolute = [
        norm(image[:, i] - energies[i] * states[:, i]) for i in eachindex(energies)
    ]
    residual_normalized = [
        residual_absolute[i] /
        max(norm(image[:, i]), abs(energies[i]), 1.0) for i in eachindex(energies)
    ]
    all(isfinite, residual_absolute) && all(isfinite, residual_normalized) ||
        error("non-finite direct residual")
    return residual_absolute, residual_normalized
end

"""Smallest squared canonical overlap between two equal-dimensional subspaces."""
function principal_subspace_fidelity(exact::AbstractMatrix, approximate::AbstractMatrix)
    size(exact, 2) == size(approximate, 2) || error("subspace rank mismatch")
    singular_values = svdvals(exact' * approximate)
    all(isfinite, singular_values) || error("non-finite principal overlaps")
    return minimum(abs2, singular_values), singular_values
end

"""Repeated, warmed wall-clock timing of an online scan."""
function online_timing(f, repeats::Integer)
    repeats >= 3 || error("at least three timing repeats are required")
    checksum = f()
    isfinite(checksum) || error("non-finite warm-up checksum")
    samples = Float64[]
    for _ in 1:repeats
        started = time_ns()
        checksum += f()
        push!(samples, (time_ns() - started) / 1e9)
    end
    isfinite(checksum) || error("non-finite timing checksum")
    return (
        samples=samples,
        minimum=minimum(samples),
        median=median(samples),
        maximum=maximum(samples),
        checksum=checksum,
    )
end

end # module
