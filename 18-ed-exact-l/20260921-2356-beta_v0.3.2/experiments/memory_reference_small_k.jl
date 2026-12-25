function old_project_small_k(H, K2; threshold)
    size(H) == size(K2) || throw(DimensionMismatch("H and K² source spaces"))
    F = eigen(Hermitian(K2))
    keep = findall(<=(threshold), F.values)
    isempty(keep) && throw(ArgumentError("no K² modes below threshold"))
    Q = F.vectors[:, keep]
    HQ = apply(H, Q)
    D = eigen(Hermitian(Q' * HQ))
    V = Q * D.vectors
    residuals = [norm(HQ * D.vectors[:, j] - D.values[j] * V[:, j])
                 for j in eachindex(D.values)]
    discarded = length(keep) < length(F.values) ? F.values[length(keep) + 1] : nothing
    normalized = [residuals[j] / max(norm(HQ * D.vectors[:, j]), abs(D.values[j]), 1)
                  for j in eachindex(D.values)]
    states = StateSet(D.values, V, normalized,
                      (method=:small_k_projection, absolute_residuals=residuals))
    (states=states, k2_eigenvalues=F.values,
     kept_max=maximum(F.values[keep]), discarded_min=discarded,
     gap=isnothing(discarded) ? nothing : discarded - maximum(F.values[keep]))
end

