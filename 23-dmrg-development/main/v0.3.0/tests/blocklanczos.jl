# Binary worker for open two-root controls with KrylovKit 0.10.4.
# The parent owns the effective Hamiltonian and counts actual applications.
# Numeric payloads are native Int64 and Float64 in column order.
using KrylovKit

# The warmup and live operators must have the same concrete callable type.
struct LocalAction
    warmup::Bool
end

function (op::LocalAction)(x::Vector{Float64})
    op.warmup && return x .* eachindex(x)
    write(stdout, UInt8('M'), x)
    flush(stdout)
    # KrylovKit modifies the returned vector during orthogonalization.
    return read!(stdin, similar(x))
end

function solve_pair(op, x1, x2, dim, tol)
    initial = Block([x1, x2])
    alg = BlockLanczos(; krylovdim=dim, tol=tol, qr_tol=1e-12,
                        maxiter=4000, eager=true)
    start = time_ns()
    values, vectors, info = eigsolve(op, initial, 2, :SR, alg)
    elapsed = (time_ns() - start) * 1e-9
    length(values) >= 2 || error("BlockLanczos returned fewer than two roots")
    return values, vectors, info, elapsed
end

function serve()
    # Diagonal 1:64 with two independent starts exercises thick restart.
    warm = solve_pair(LocalAction(true), ones(64), [(-1.0)^i for i in 1:64], 16, 1e-9)
    warm[3].numiter > 1 || error("warmup did not exercise restart")
    write(stdout, UInt8('R'))
    flush(stdout)
    while true
        n = read(stdin, Int64)
        n == 0 && return
        dim = read(stdin, Int64)
        tol = read(stdin, Float64)
        n >= 2 && dim >= 4 && isfinite(tol) && tol > 0 || error("invalid solve request")
        x1 = read!(stdin, Vector{Float64}(undef, n))
        x2 = read!(stdin, similar(x1))
        d, v, info, elapsed = solve_pair(LocalAction(false), x1, x2, dim, tol)
        write(stdout, UInt8('D'), Int64(info.converged), Int64(info.numiter),
              Int64(info.numops), elapsed, d[1], d[2], v[1], v[2])
        flush(stdout)
    end
end

serve()
