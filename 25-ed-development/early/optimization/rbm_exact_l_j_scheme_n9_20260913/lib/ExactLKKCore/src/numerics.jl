"""Certified complete-dense solver policy.

The public solver deliberately uses the complete dense symmetric spectrum.
A single-start iterative solve can certify residuals of returned vectors but
cannot certify every direction in an exactly degenerate eigenspace. Operators
above `dense_limit` therefore fail closed.
"""
Base.@kwdef struct ExactLSolverConfig
    requested_states::Int = 8
    residual_tol::Float64 = 1.0e-6
    cluster_atol::Float64 = 1.0e-10
    cluster_rtol::Float64 = 1.0e-9
    dense_limit::Int = 512
    hermiticity_tol::Float64 = 2.0e-11
end

function _check_solver_config(config::ExactLSolverConfig, dimension::Int)
    dimension > 1 || error("exact-angular operator dimension must exceed one")
    config.requested_states >= 1 || error("requested_states must be positive")
    config.requested_states < dimension ||
        error("requested_states must be smaller than dimension=$dimension")
    isfinite(config.residual_tol) && config.residual_tol > 0 ||
        error("residual_tol must be finite and positive")
    isfinite(config.cluster_atol) && config.cluster_atol >= 0 ||
        error("cluster_atol must be finite and non-negative")
    isfinite(config.cluster_rtol) && config.cluster_rtol >= 0 ||
        error("cluster_rtol must be finite and non-negative")
    config.dense_limit >= 2 || error("dense_limit must be at least two")
    isfinite(config.hermiticity_tol) && config.hermiticity_tol >= 0 ||
        error("hermiticity_tol must be finite and non-negative")
    return nothing
end

function relative_residual(operator, value::Real, state::AbstractVector)
    acted = operator * Vector{Float64}(state)
    return norm(acted - Float64(value) * state) /
           max(norm(acted), abs(Float64(value)), 1.0)
end

function _rayleigh_ritz(operator, values::Vector{Float64},
                        vectors::Matrix{Float64})
    order = sortperm(values)
    ordered_vectors = vectors[:, order]
    decomposition = svd(ordered_vectors; full=false)
    rank_tolerance = max(size(ordered_vectors)...) * eps(Float64) *
                     maximum(decomposition.S)
    minimum(decomposition.S) > rank_tolerance ||
        error("rank-deficient returned eigenspace before Rayleigh--Ritz")
    q = decomposition.U
    acted = hcat((operator * Vector(view(q, :, j)) for j in axes(q, 2))...)
    projected = q' * acted
    refined = eigen(Symmetric((projected + projected') / 2))
    states = q * refined.vectors
    gram_defect = opnorm(states' * states - I, 2)
    gram_defect <= 1.0e-10 ||
        error("Rayleigh--Ritz orthogonality failed: $gram_defect")
    return Vector{Float64}(refined.values), Matrix{Float64}(states),
           (minimum_input_singular_value=minimum(decomposition.S),
            rank_tolerance=rank_tolerance,
            gram_operator_norm=gram_defect)
end

@inline function _same_cluster(a::Real, b::Real, atol::Real, rtol::Real)
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b), 1.0)
end

"""Return the prefix ending at the complete cluster containing `requested`."""
function cluster_complete_prefix(values::AbstractVector{<:Real},
                                 requested::Integer;
                                 atol::Real=1.0e-10,
                                 rtol::Real=1.0e-9)
    all(isfinite, values) || error("cluster analysis requires finite eigenvalues")
    issorted(values) || error("cluster analysis requires sorted eigenvalues")
    1 <= requested < length(values) ||
        error("requested cutoff must have at least one guard value")
    stop = Int(requested)
    while stop < length(values) &&
          _same_cluster(values[stop], values[stop + 1], atol, rtol)
        stop += 1
    end
    stop < length(values) || error(
        "the requested cutoff cluster reaches the full-spectrum boundary; " *
        "no guard eigenvalue exists beyond it")
    return stop
end

function _dense_solve(operator)
    decomposition = eigen(Symmetric(Matrix{Float64}(operator)))
    dimension = length(decomposition.values)
    return Vector{Float64}(decomposition.values),
           Matrix{Float64}(decomposition.vectors),
           (family="dense-symmetric-complete", converged=dimension,
            numiter=0, numops=0)
end

"""Solve and publish a multiplicity-certified low-spectrum prefix."""
function solve_lowest(operator;
                      config::ExactLSolverConfig=ExactLSolverConfig())
    size(operator, 1) == size(operator, 2) || error("operator must be square")
    dimension = size(operator, 1)
    _check_solver_config(config, dimension)
    _finite_matrix(operator) || error("operator contains non-finite values")
    defect = norm(operator - operator') / max(norm(operator), 1.0)
    isfinite(defect) && defect <= config.hermiticity_tol || error(
        "operator is not Hermitian: relative defect=$defect")
    dimension <= config.dense_limit || error(
        "dimension=$dimension exceeds certified dense_limit=" *
        "$(config.dense_limit); iterative publication is disabled until " *
        "block/multistart multiplicity certification is implemented")

    raw_values, raw_vectors, solver = _dense_solve(operator)
    values, vectors, refinement = _rayleigh_ritz(
        operator, raw_values, raw_vectors)
    residuals = [relative_residual(operator, values[i], view(vectors, :, i))
                 for i in eachindex(values)]
    all(isfinite, residuals) || error("non-finite refined residual")
    publication_count = cluster_complete_prefix(
        values, config.requested_states;
        atol=config.cluster_atol, rtol=config.cluster_rtol)
    certified_count = something(findfirst(>(config.residual_tol), residuals),
                                length(residuals) + 1) - 1
    certified_count >= publication_count + 1 || error(
        "only $certified_count contiguous Ritz states pass residual tolerance; " *
        "need $(publication_count + 1) including the cutoff guard")

    return (
        values=values[1:publication_count],
        vectors=vectors[:, 1:publication_count],
        solved_values=values,
        solved_vectors=vectors,
        residuals=residuals,
        report=(dimension=dimension,
            requested_states=config.requested_states,
            published_states=publication_count,
            solve_states=length(values),
            cutoff_cluster_extended=publication_count-config.requested_states,
            cutoff_gap=values[publication_count + 1] - values[publication_count],
            maximum_published_residual=maximum(residuals[1:publication_count]),
            maximum_solved_residual=maximum(residuals),
            solver=solver,
            refinement=refinement,
            precision="Float64",
            multiplicity_certified=true,
            multiplicity_certificate="complete_dense_spectrum"),
    )
end
