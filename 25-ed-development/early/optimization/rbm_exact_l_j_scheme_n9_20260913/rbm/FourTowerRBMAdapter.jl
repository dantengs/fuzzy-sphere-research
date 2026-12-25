module FourTowerRBMAdapter

using LinearAlgebra

include(joinpath(@__DIR__, "..", "exact_l_backend", "FourTowerDQCP.jl"))
using .FourTowerDQCP
include(joinpath(@__DIR__, "RBMCore.jl"))
using .RBMCore

export ExactLBackend, MatrixFreeComponent, affine_operator, apply_affine,
       apply_hden, apply_hpair, build_four_tower_backend,
       build_four_tower_lazy_backend, build_four_tower_edge_lazy_backend,
       build_operator_backend, build_lazy_backend, solve_lowest, train_ec

"""Minimal matrix-free component accepted by RBMCore and the Lanczos oracle."""
struct MatrixFreeComponent <: AbstractMatrix{Float64}
    dimension::Int
    action!::Function
end

Base.size(A::MatrixFreeComponent) = (A.dimension, A.dimension)
function LinearAlgebra.mul!(
    y::AbstractVector{Float64}, A::MatrixFreeComponent,
    x::AbstractVector{Float64},
)
    length(y) == A.dimension == length(x) || throw(DimensionMismatch())
    A.action!(y, x)
    return y
end
Base.:*(A::MatrixFreeComponent, x::AbstractVector{Float64}) =
    mul!(zeros(Float64, A.dimension), A, x)

mutable struct AffineMatrixFreeOperator <: AbstractMatrix{Float64}
    hden::MatrixFreeComponent
    hpair::MatrixFreeComponent
    coupling::Float64
    temporary::Vector{Float64}
end

Base.size(A::AffineMatrixFreeOperator) = size(A.hden)
function LinearAlgebra.mul!(
    y::AbstractVector{Float64}, A::AffineMatrixFreeOperator,
    x::AbstractVector{Float64},
)
    length(A.temporary) == length(x) == length(y) || throw(DimensionMismatch())
    mul!(y, A.hden, x)
    mul!(A.temporary, A.hpair, x)
    @. y += A.coupling * A.temporary
    return y
end
Base.:*(A::AffineMatrixFreeOperator, x::AbstractVector{Float64}) =
    mul!(zeros(Float64, size(A, 1)), A, x)

"""
Unified exact-L backend contract.

The future N=9 lazy action only needs to supply the same two in-place
component callbacks through `build_lazy_backend`; RBMCore is independent of
the FourTower storage choice.
"""
struct ExactLBackend
    N::Int
    dimension::Int
    label::String
    hden::MatrixFreeComponent
    hpair::MatrixFreeComponent
    solver::Symbol
    dense_hden::Union{Nothing,Matrix{Float64}}
    dense_hpair::Union{Nothing,Matrix{Float64}}
    native::Any
end

function component(native_operator)
    dimension = size(native_operator, 1)
    return MatrixFreeComponent(
        dimension,
        (y, x) -> mul!(y, native_operator, x),
    )
end

function product_component(native_operator)
    dimension = size(native_operator, 1)
    return MatrixFreeComponent(
        dimension,
        (y, x) -> copyto!(y, native_operator * x),
    )
end

function build_four_tower_backend(N::Int; sample_pairs::Int=0)
    if N == 6
        sector = FourTowerDQCP.build_sector(N; two_L=0, q1=0, q2=0)
        den_native = FourTowerDQCP.FourOperator(sector, :Hden)
        pair_native = FourTowerDQCP.FourOperator(sector, :Hpair)
        dense_den = FourTowerDQCP.dense_component(sector, :Hden)
        dense_pair = FourTowerDQCP.dense_component(sector, :Hpair)
        return ExactLBackend(
            N, sector.dim, "FourSector:L=0:q1=q2=0", component(den_native),
            component(pair_native), :dense_exact, dense_den, dense_pair, sector,
        )
    elseif N == 8
        sector = FourTowerDQCP.build_packed_sector(
            N; two_L=0, q1=0, q2=0, sample_pairs=sample_pairs,
        )
        den_native = FourTowerDQCP.PackedFourOperator(sector, :Hden)
        pair_native = FourTowerDQCP.PackedFourOperator(sector, :Hpair)
        return ExactLBackend(
            N, sector.dim, "PackedFourSector:L=0:q1=q2=0", component(den_native),
            component(pair_native), :lanczos, nothing, nothing, sector,
        )
    elseif N == 9
        error(
            "N=9 is lazy-only; call build_four_tower_lazy_backend(9), then " *
            "run the separate resource/scientific preflight before eigensolving",
        )
    end
    error("validated direct FourTower adapter supports N=6 or N=8")
end

function build_lazy_backend(
    N::Int, dimension::Int, hden_mul!::Function, hpair_mul!::Function;
    label="lazy-exact-L:L=0:q1=q2=0", native=nothing,
)
    dimension > 0 || error("lazy backend dimension must be positive")
    hden = MatrixFreeComponent(dimension, hden_mul!)
    hpair = MatrixFreeComponent(dimension, hpair_mul!)
    return ExactLBackend(
        N, dimension, String(label), hden, hpair, :lanczos,
        nothing, nothing, native,
    )
end

"""Wrap any same-sized matrix-free Hden/Hpair operator pair for RBMCore."""
function build_operator_backend(
    N::Int, hden_operator, hpair_operator;
    label="operator-exact-L:L=0", native=nothing,
)
    size(hden_operator) == size(hpair_operator) || throw(DimensionMismatch())
    size(hden_operator, 1) == size(hden_operator, 2) || throw(DimensionMismatch())
    return ExactLBackend(
        N, size(hden_operator, 1), String(label),
        product_component(hden_operator), product_component(hpair_operator),
        :lanczos, nothing, nothing, native,
    )
end

"""Default N=9 FourTower bridge: grouped block-lazy action, with no packed CSC."""
function build_four_tower_lazy_backend(N::Int=9)
    sector = FourTowerDQCP.build_block_lazy_sector(N; two_L=0, q1=0, q2=0)
    den_native = FourTowerDQCP.BlockLazyOperator(sector, :Hden)
    pair_native = FourTowerDQCP.BlockLazyOperator(sector, :Hpair)
    return ExactLBackend(
        N, sector.dim, "BlockLazyFourSector:L=0:q1=q2=0", component(den_native),
        component(pair_native), :lanczos, nothing, nothing, sector,
    )
end

"""Reference/diagnostic edge-wise lazy action; not the N=9 benchmark default."""
function build_four_tower_edge_lazy_backend(N::Int=9)
    sector = FourTowerDQCP.build_lazy_sector(N; two_L=0, q1=0, q2=0)
    den_native = FourTowerDQCP.LazyFourOperator(sector, :Hden)
    pair_native = FourTowerDQCP.LazyFourOperator(sector, :Hpair)
    return ExactLBackend(
        N, sector.dim, "EdgeLazyFourSector:L=0:q1=q2=0", component(den_native),
        component(pair_native), :lanczos, nothing, nothing, sector,
    )
end

affine_operator(backend::ExactLBackend, coupling::Real) =
    AffineMatrixFreeOperator(
        backend.hden, backend.hpair, Float64(coupling),
        zeros(Float64, backend.dimension),
    )

function apply_columns(component::MatrixFreeComponent, states::AbstractMatrix{<:Real})
    size(states, 1) == component.dimension || throw(DimensionMismatch())
    result = Matrix{Float64}(undef, component.dimension, size(states, 2))
    for index in axes(states, 2)
        mul!(view(result, :, index), component, Vector{Float64}(view(states, :, index)))
    end
    return result
end

apply_hden(backend::ExactLBackend, states::AbstractVector{<:Real}) =
    backend.hden * Float64.(states)
apply_hpair(backend::ExactLBackend, states::AbstractVector{<:Real}) =
    backend.hpair * Float64.(states)
apply_hden(backend::ExactLBackend, states::AbstractMatrix{<:Real}) =
    apply_columns(backend.hden, states)
apply_hpair(backend::ExactLBackend, states::AbstractMatrix{<:Real}) =
    apply_columns(backend.hpair, states)

function apply_affine(backend::ExactLBackend, coupling::Real, states)
    return apply_hden(backend, states) + Float64(coupling) .* apply_hpair(backend, states)
end

function normalized_residuals(backend, coupling, energies, states)
    image = apply_affine(backend, coupling, states)
    absolute = [
        norm(image[:, index] - energies[index] .* states[:, index])
        for index in eachindex(energies)
    ]
    normalized = [
        absolute[index] /
        max(norm(image[:, index]), abs(energies[index]), 1.0)
        for index in eachindex(energies)
    ]
    return absolute, normalized
end

"""Independent lowest-state baseline for snapshot and query regression."""
function solve_lowest(
    backend::ExactLBackend, coupling::Real, nstates::Int;
    krylov_dim::Int=160,
)
    1 <= nstates <= backend.dimension || error("invalid state count")
    started = time_ns()
    if backend.solver == :dense_exact
        decomposition = eigen(Symmetric(
            backend.dense_hden + Float64(coupling) .* backend.dense_hpair,
        ))
        energies = decomposition.values[1:nstates]
        states = decomposition.vectors[:, 1:nstates]
        iterations = backend.dimension
    elseif backend.solver == :lanczos
        energies, states, _, iterations = FourTowerDQCP.lanczos_lowest(
            affine_operator(backend, coupling);
            nev=nstates, krylov_dim=krylov_dim,
        )
    else
        error("unknown exact-L solver $(backend.solver)")
    end
    for state in eachcol(states)
        state ./= norm(state)
    end
    residual_absolute, residual_normalized = normalized_residuals(
        backend, coupling, energies, states,
    )
    orthogonality_error = opnorm(states' * states - I, Inf)
    all(isfinite, energies) && all(isfinite, states) &&
        all(isfinite, residual_normalized) || error("non-finite exact-L eigensystem")
    return (
        coupling=Float64(coupling), energies=Vector{Float64}(energies),
        states=Matrix{Float64}(states), residual_absolute=residual_absolute,
        residual_normalized=residual_normalized,
        orthogonality_error=orthogonality_error, iterations=iterations,
        seconds=(time_ns() - started) / 1e9,
    )
end

"""Build one EC space from independently solved snapshot blocks."""
function train_ec(
    backend::ExactLBackend, snapshot_couplings;
    snapshot_states::Int=4, rank_drop_tol=1e-10, krylov_dim=160,
)
    started = time_ns()
    Q = zeros(Float64, backend.dimension, 0)
    snapshots = NamedTuple[]
    for coupling in snapshot_couplings
        exact = solve_lowest(
            backend, coupling, snapshot_states; krylov_dim=krylov_dim,
        )
        Q, accepted, innovations = append_orthonormal_block(
            Q, exact.states; drop_tol=rank_drop_tol,
        )
        for index in 1:snapshot_states
            push!(snapshots, (
                coupling=Float64(coupling), state_index=index,
                energy=exact.energies[index],
                exact_residual=exact.residual_normalized[index],
                accepted=accepted[index], innovation=innovations[index],
                solve_seconds=exact.seconds, iterations=exact.iterations,
            ))
        end
    end
    reduced = build_reduced_model(
        states -> apply_hden(backend, states),
        states -> apply_hpair(backend, states), Q,
    )
    return (
        model=reduced, snapshots=snapshots,
        orthogonality=orthogonality_diagnostics(Q),
        seconds=(time_ns() - started) / 1e9,
    )
end

end # module
