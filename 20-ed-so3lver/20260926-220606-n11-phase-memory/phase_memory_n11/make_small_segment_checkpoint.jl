#!/usr/bin/env julia
# Small-N preflight only. Production N11 must reuse its existing SHA-gated checkpoint.
include(joinpath(@__DIR__, "phase_pair.jl"))

function main(args=ARGS)
    length(args) == 2 || error("Usage: make_small_segment_checkpoint.jl N output_directory")
    nm = parse(Int, args[1])
    nm in (4, 6) || error("Only N=4/6 gates are supported")
    path = args[2]
    !ispath(path) || error("Refusing to overwrite $path")
    m = model(nm, 0.9437)
    spaces = BuildSegSpaces(nm * 2, m.sec_pt, m.qnd_pt,
        m.tms_lzlp_pt, m.tms_c2, [Float64[sx * (sx + 1)] for sx in 0:2])
    mkpath(path)
    meta = (nm=nm, package_sha=source_tree_sha(dirname(pathof(FuzzifiED))),
        runner_sha=sha_file(FROZEN_RUNNER))
    data = joinpath(path, "payload.jls")
    open(data, "w") do io
        serialize(io, (meta=meta, spaces=spaces))
    end
    write(joinpath(path, "sha256.txt"), sha_file(data) * "\n")
    println("N=$nm segment_sha256=$(sha_file(data))")
end

main()
