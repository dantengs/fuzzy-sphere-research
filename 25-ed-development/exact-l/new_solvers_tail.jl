function project_nullspace_subspace(H_sub::AbstractMatrix{T}, C2_sub::AbstractMatrix{T};
                                    target_casimir::Real=0.0, nev::Int=6, tol_null::Real=0.05) where T<:Number
    m = size(H_sub, 1)
    c0 = Float64(target_casimir)
    
    # Spectral decomposition of Casimir in subspace
    F_c2 = ishermitian(C2_sub) ? eigen(Hermitian(Matrix(C2_sub))) : eigen(Matrix(C2_sub))
    evals = real.(F_c2.values)
    evecs = F_c2.vectors
    
    # Identify eigenvalues strictly matching target Casimir within tol_null
    devs = abs.(evals .- c0)
    matching = findall(d -> d <= tol_null, devs)
    
    # F01 FIX: Strictly do not sort and borrow non-target states to make up nev!
    d = length(matching)
    if d == 0
        return (values=Float64[], ritz_coords=zeros(T, m, 0), c2_dev=Float64[],
                casimir_residuals=Float64[], null_dim=0, status=:insufficient_candidates)
    end
    
    Q_null = evecs[:, matching] # m x d
    
    # Project H_sub into irrep subspace
    H_null_raw = adjoint(Q_null) * H_sub * Q_null
    H_null = ishermitian(H_null_raw) ? Hermitian(Matrix(H_null_raw)) : Matrix(H_null_raw)
    
    # Diagonalize in irrep subspace
    F_h = eigen(H_null)
    k = min(nev, d)
    
    E_targets = real.(F_h.values[1:k])
    # Coordinates in m-dim Krylov space:
    Y_ritz = Q_null * F_h.vectors[:, 1:k] # m x k
    
    # F02 FIX: Compute full operator residuals ||(C2_sub - c0*I)*y||
    cas_res = zeros(Float64, k)
    c2_devs = zeros(Float64, k)
    for i in 1:k
        y = view(Y_ritz, :, i)
        c2_y = C2_sub * y
        cas_res[i] = norm(c2_y - c0 * y)
        c2_devs[i] = abs(real(dot(y, c2_y)) - c0)
    end
    
    status = (k >= nev) ? :converged : :insufficient_candidates
    return (values=E_targets, ritz_coords=Y_ritz, c2_dev=c2_devs,
            casimir_residuals=cas_res, null_dim=d, status=status)
end
