"""Remove the arbitrary phase of a complex constraint row and return its real part."""
function phase_fixed_real_row(values; pivot_tol::Real=1.0e-14)
    !isempty(values) || throw(ArgumentError("constraint row must be non-empty"))
    all(isfinite, real.(values)) && all(isfinite, imag.(values)) ||
        throw(ArgumentError("constraint row contains non-finite values"))
    isfinite(pivot_tol) && pivot_tol >= 0 ||
        throw(ArgumentError("pivot_tol must be finite and non-negative"))
    pivot = argmax(abs.(values))
    abs(values[pivot]) > pivot_tol || return zeros(length(values)), 0.0
    phased = values .* exp(-im * angle(values[pivot]))
    imaginary_fraction = norm(imag.(phased)) / max(norm(phased), eps())
    return real.(phased), imaginary_fraction
end

"""Solve a real constraint system after norm-scaling its columns."""
function scaled_real_constraint_solve(constraints::AbstractMatrix{<:Real},
                                      target::AbstractVector{<:Real};
                                      residual_rtol::Real=1.0e-8,
                                      rank_rtol::Union{Nothing,Real}=nothing,
                                      require_full_rank::Bool=true)
    size(constraints, 1) == length(target) ||
        throw(DimensionMismatch("constraint rows must match target length"))
    size(constraints, 1) >= 1 && size(constraints, 2) >= 1 ||
        throw(ArgumentError("constraint system must be non-empty"))
    all(isfinite, constraints) && all(isfinite, target) ||
        throw(ArgumentError("constraint system contains non-finite values"))
    isfinite(residual_rtol) && residual_rtol >= 0 ||
        throw(ArgumentError("residual_rtol must be finite and non-negative"))
    matrix = Matrix{Float64}(constraints)
    rhs = Vector{Float64}(target)
    column_scale = [max(norm(matrix[:, i]), eps(Float64))
                    for i in axes(matrix, 2)]
    scaled_constraints = matrix * Diagonal(1 ./ column_scale)
    decomposition = svd(scaled_constraints)
    scale = maximum(decomposition.S)
    default_tolerance = max(size(matrix)...) * eps(Float64) *
                        max(scale, eps(Float64))
    tolerance = isnothing(rank_rtol) ? default_tolerance :
                Float64(rank_rtol) * max(scale, eps(Float64))
    isfinite(tolerance) && tolerance >= 0 ||
        throw(ArgumentError("rank tolerance must be finite and non-negative"))
    effective_rank = count(>(tolerance), decomposition.S)
    relative = tolerance / max(scale, eps(Float64))
    scaled_coefficients = pinv(scaled_constraints; rtol=relative) * rhs
    coefficients = scaled_coefficients ./ column_scale
    residual = matrix * coefficients - rhs
    residual_norm = norm(residual)
    full_rank = effective_rank == size(matrix, 2)
    accepted = (!require_full_rank || full_rank) &&
        size(matrix, 1) >= size(matrix, 2) &&
        residual_norm <= residual_rtol * max(norm(rhs), 1.0)
    condition_nonzero = effective_rank == 0 ? Inf :
        decomposition.S[1] / decomposition.S[effective_rank]
    diagnostics = (effective_rank=effective_rank, full_rank=full_rank,
        condition_nonzero=condition_nonzero,
        scaled_coefficient_norm=norm(scaled_coefficients),
        constraint_count=size(matrix, 1), variable_count=size(matrix, 2),
        residual=residual, residual_norm=residual_norm,
        rank_tolerance=tolerance, accepted=accepted)
    return (coefficients=coefficients,
            scaled_coefficients=scaled_coefficients,
            column_scale=column_scale,
            singular_values=decomposition.S,
            residual=residual, diagnostics=diagnostics)
end

solve_scaled_real_constraints(args...; kwargs...) =
    scaled_real_constraint_solve(args...; kwargs...)
