"""SVD alignment of orthonormal equal-rank subspaces in a common physical basis."""
function align_subspace(reference::AbstractMatrix, current::AbstractMatrix)
    size(reference) == size(current) || throw(DimensionMismatch("subspace dimensions"))
    size(reference, 2) > 0 || throw(ArgumentError("empty subspace"))
    for Q in (reference, current)
        norm(Q' * Q - I) <= 1e-8 * max(1, size(Q, 2)) ||
            throw(ArgumentError("subspace columns must be orthonormal"))
    end
    F = svd(reference' * current)
    rotation = F.V * F.U'
    (V=current * rotation, rotation=rotation, overlaps=F.S,
     fidelity=minimum(abs2, F.S))
end

"""Align explicitly paired energy clusters; never rotate distinct clusters together.

`clusters` is a collection of `(reference_indices,current_indices)` pairs chosen
using energy and physical quantum numbers. For near degeneracy the rotated
columns need not be eigenvectors; the returned energy matrix retains this fact.
"""
function track_subspaces(reference::StateSet, current::StateSet, clusters)
    V = Matrix{promote_type(eltype(reference.V), eltype(current.V))}(current.V)
    rotation = Matrix{eltype(V)}(I, size(V, 2), size(V, 2))
    used = Set{Int}()
    reference_used = Set{Int}()
    overlaps = []
    for (old, new) in clusters
        any(i -> i in used, new) && throw(ArgumentError("overlapping current clusters"))
        any(i -> i in reference_used, old) && throw(ArgumentError("overlapping reference clusters"))
        result = align_subspace(view(reference.V,:,old), view(current.V,:,new))
        V[:, new] = result.V
        rotation[new, new] = result.rotation
        union!(used, new)
        union!(reference_used, old)
        push!(overlaps, result.overlaps)
    end
    (V=V, rotation=rotation, energy_matrix=rotation' * Diagonal(current.E) * rotation,
     overlaps=overlaps)
end
