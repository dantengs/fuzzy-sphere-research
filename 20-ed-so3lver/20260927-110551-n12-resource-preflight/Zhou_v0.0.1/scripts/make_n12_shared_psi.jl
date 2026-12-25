#!/usr/bin/env julia
# Create one SHA-pinned raw Float64 input vector for both N12 pair capacity runs.
# It has no physical interpretation and is never used for an eigensolve.
using LinearAlgebra
using Random
using SHA
using Printf

const SEED = 20260926
sha_file(path) = open(io -> bytes2hex(sha256(io)), path)

function main(args=ARGS)
    length(args) == 2 || error("Usage: make_n12_shared_psi.jl N /path/to/max_pair_psi_f64le.bin")
    nm = parse(Int, args[1])
    dim = nm == 12 ? 158405709 : nm == 6 ? 551 : nm == 4 ? 15 : error("N must be 4, 6, or 12")
    out = abspath(args[2])
    digest = out * ".sha256"
    mkpath(dirname(out))
    if isfile(out) && isfile(digest)
        filesize(out) == 8dim || error("Existing shared vector has wrong byte count")
        hash = sha_file(out)
        hash == strip(read(digest, String)) || error("Existing vector SHA mismatch")
        println("REUSE_SHARED_PSI N=$nm D=$dim bytes=$(filesize(out)) sha256=$hash")
        return
    end
    !ispath(out) && !ispath(digest) || error("Incomplete shared vector; manual audit required")
    reinterpret(UInt8, [1.0])[end] == 0x3f || error("Host is not little-endian")
    BLAS.set_num_threads(1)
    rng = MersenneTwister(SEED)
    psi = randn(rng, Float64, dim)
    psi ./= norm(psi)
    all(isfinite, psi) || error("Nonfinite shared input")
    tmp = tempname(dirname(out))
    try
        open(tmp, "w") do io
            write(io, psi)
            flush(io)
        end
        filesize(tmp) == 8dim || error("Written vector byte count mismatch")
        hash = sha_file(tmp)
        mv(tmp, out)
        side = tempname(dirname(out))
        try
            write(side, hash * "\n")
            mv(side, digest)
        finally
            ispath(side) && rm(side; force=true)
        end
        @printf("CREATED_SHARED_PSI N=%d D=%d bytes=%d norm=%.17g seed=%d sha256=%s\n",
            nm, dim, filesize(out), norm(psi), SEED, hash)
    finally
        ispath(tmp) && rm(tmp; force=true)
    end
end

main()
