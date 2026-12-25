#!/usr/bin/env julia
using SHA
include(joinpath(@__DIR__,"KKProjection.jl"))
using .KKProjection
root=ARGS[1]
for (key,expected_sha) in
    (("s0_s0","86558639efa3b6b876a2289cc8905bcf29223864f413ca577e5186bedb4fe9a0"),
     ("s0_s1","664d285e66c193ebe5d65df8380df7e981eb622973629392d0dfb1a421684c20"))
    path=joinpath(root,"pairs",key*".ckpt")
    payload=joinpath(path,"payload.jls")
    actual=open(io->bytes2hex(sha256(io)),payload)
    actual==expected_sha || error("Original pilot pair payload changed: $key")
    saved=checked_checkpoint(path)
    saved.schema=="zhou-kk-pair-v1" && saved.N==10 && saved.key==key ||
        error("Pair schema mismatch: $key")
    length(saved.source_energy)==size(saved.overlap_density,2) &&
        length(saved.target_energy)==size(saved.overlap_density,1) ||
        error("Pair state overlap shape mismatch: $key")
    println("PASS RESUME $key payload_sha256=$actual")
end
