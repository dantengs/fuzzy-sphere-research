using LinearAlgebra
function _snapshot_basis(X; drop_tol=1e-10)
    0 <= drop_tol < 1 || throw(ArgumentError("drop_tol must lie in [0,1)"))
    Q = Matrix{float(eltype(X))}(undef, size(X, 1), 0)
    for x in eachcol(X)
        v = Vector{eltype(Q)}(x)
        scale = norm(v)
        isfinite(scale) || throw(ArgumentError("nonfinite snapshot"))
        scale == 0 && continue
        for _ in 1:2
            v -= Q * (Q' * v)
        end
        norm(v) > drop_tol * scale && (Q = hcat(Q, v / norm(v)))
    end
    size(Q, 2) > 0 || throw(ArgumentError("snapshots span an empty space"))
    Q
end


