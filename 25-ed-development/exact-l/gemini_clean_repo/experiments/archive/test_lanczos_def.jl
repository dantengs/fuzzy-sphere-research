using LinearAlgebra, SparseArrays, Random

# Simple Lanczos with full reorthogonalization
function simple_lanczos(Aop, n::Int; nev=1, maxiter=200, tol=1e-10)
    V = zeros(Float64, n, maxiter + 1)
    T = zeros(Float64, maxiter, maxiter)
    
    # Random initial vector
    rng = MersenneTwister(42)
    v1 = randn(rng, n)
    v1 ./= norm(v1)
    V[:, 1] = v1
    
    beta = 0.0
    k_converged = maxiter
    
    for j in 1:maxiter
        # w = A * v_j
        w = Aop(V[:, j])
        
        # Orthogonalize against previous vectors
        for i in 1:j
            alpha_ij = dot(V[:, i], w)
            if i == j
                T[j, j] = alpha_ij
            else
                T[i, j] = alpha_ij
                T[j, i] = alpha_ij
            end
            w .-= alpha_ij .* V[:, i]
        end
        # Re-orthogonalize (CGS2) for stability
        for i in 1:j
            s = dot(V[:, i], w)
            w .-= s .* V[:, i]
            T[i, j] += s
            if i != j
                T[j, i] += s
            end
        end
        
        beta = norm(w)
        if j < maxiter
            T[j+1, j] = beta
            T[j, j+1] = beta
            V[:, j+1] = w ./ beta
        end
        
        # Diagonalize small tridiagonal/symmetric T[1:j, 1:j]
        if j >= nev + 2 && j % 2 == 0
            evals, evecs = eigen(Symmetric(T[1:j, 1:j]))
            res = abs(beta * evecs[j, 1])
            if res < tol
                k_converged = j
                # Compute Ritz vector
                ritz_vec = V[:, 1:j] * evecs[:, 1]
                return (values=evals[1:nev], vector=ritz_vec, iters=j, residual=res)
            end
        end
    end
    
    evals, evecs = eigen(Symmetric(T[1:maxiter, 1:maxiter]))
    ritz_vec = V[:, 1:maxiter] * evecs[:, 1]
    res = abs(beta * evecs[maxiter, 1])
    return (values=evals[1:nev], vector=ritz_vec, iters=maxiter, residual=res)
end

println("simple_lanczos defined")
