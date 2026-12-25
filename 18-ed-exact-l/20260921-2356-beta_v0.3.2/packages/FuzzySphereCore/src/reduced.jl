"""Orthonormal snapshot basis, affine images Hq*Q, and projected Hamiltonians."""
struct ReducedBasis{F,Q,W,A}
    family::F
    Q::Q
    images::W
    projected::A
end

_snapshot_basis(X::AbstractMatrix;drop_tol=1e-10)=_snapshot_blocks((X,);drop_tol)

function _snapshot_blocks(blocks; drop_tol=1e-10)
    0 <= drop_tol < 1 || throw(ArgumentError("drop_tol must lie in [0,1)"))
    T=float(promote_type(map(eltype,blocks)...))
    Q = Matrix{T}(undef, size(first(blocks), 1), sum(size(B,2) for B in blocks))
    k=0
    for B in blocks, x in eachcol(B)
        v = Vector{eltype(Q)}(x)
        scale = norm(v)
        isfinite(scale) || throw(ArgumentError("nonfinite snapshot"))
        scale == 0 && continue
        active=view(Q,:,1:k)
        for _ in 1:2
            v -= active * (active' * v)
        end
        if norm(v) > drop_tol * scale
            k+=1
            Q[:,k]=v/norm(v)
        end
    end
    k > 0 || throw(ArgumentError("snapshots span an empty space"))
    k==size(Q,2) ? Q : Q[:,1:k]
end

"""Build a reduced basis from columns, or a collection of StateSets/matrices."""
function reduced_basis(family, snapshots; drop_tol=1e-10)
    blocks = snapshots isa AbstractMatrix ? (snapshots,) :
        [s isa StateSet ? s.V : s for s in snapshots]
    Q = _snapshot_blocks(blocks; drop_tol)
    images = map(H -> apply(action_workspace(H), Q), family.terms)
    projected = map(W -> Q' * W, images)
    ReducedBasis(family, Q, images, projected)
end

"""Ritz states with full-space residual norms, without residual-Gram cancellation."""
function reduced_states(rb::ReducedBasis, theta; nev=1)
    1 <= nev <= size(rb.Q, 2) || throw(ArgumentError("nev exceeds reduced rank"))
    c = rb.family.coefficients(theta)
    length(c) == length(rb.projected) || throw(DimensionMismatch("affine coefficients"))
    A = sum(c[q] * rb.projected[q] for q in eachindex(c))
    norm(A - A') <= 1e-10 * max(norm(A), 1) ||
        throw(ArgumentError("combined reduced Hamiltonian is not Hermitian"))
    F = eigen(Hermitian(A))
    E, Y = F.values[1:nev], F.vectors[:, 1:nev]
    V = rb.Q * Y
    HV = sum(c[q] * (rb.images[q] * Y) for q in eachindex(c))
    residuals = [norm(HV[:, j] - E[j] * V[:, j]) for j in 1:nev]
    normalized = [residuals[j] / max(norm(HV[:, j]), abs(E[j]), 1) for j in 1:nev]
    StateSet(E, V, normalized, (method=:reduced, absolute_residuals=residuals))
end

"""Rectangular operator Qtarget† O Qsource; both bases share the action's conventions."""
reduce_operator(O, target::ReducedBasis, source::ReducedBasis) =
    target.Q' * apply(O, source.Q)

"""Small candidate-pool greedy enrichment using absolute full Ritz residuals.

Returns the final basis, sampled parameters and worst residual history. A small
residual certifies eigenpair accuracy, not that an unsampled ground state exists
inside this space; use independent holdout solves to check the desired branch.
"""
function greedy_basis(family, candidates; initial=first(candidates), nev=1,
                      tol=1e-7, solve_tol=1e-10, max_steps=length(candidates))
    tol >= 0 && max_steps >= 1 || throw(ArgumentError("invalid greedy limits"))
    snapshots = [lowest_states(at(family, initial); nev, tol=solve_tol).V]
    sampled = [initial]
    history = Float64[]
    rb = reduced_basis(family, snapshots)
    for step in 1:max_steps
        errors = [maximum(reduced_states(rb, t; nev).info.absolute_residuals) for t in candidates]
        worst = argmax(errors)
        push!(history, errors[worst])
        (errors[worst] <= tol || step == max_steps) && break
        theta = candidates[worst]
        push!(sampled, theta)
        push!(snapshots, lowest_states(at(family, theta); nev, tol=solve_tol).V)
        rb = reduced_basis(family, snapshots)
    end
    (basis=rb, sampled=sampled, residual_history=history)
end
