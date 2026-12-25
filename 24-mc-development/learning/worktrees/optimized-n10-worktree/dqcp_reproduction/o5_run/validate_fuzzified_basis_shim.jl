#!/usr/bin/env julia

using Printf
using SHA

include(joinpath(@__DIR__, "o5_vector_scan.jl"))

function sector_spec(tag)
    table = Dict(
        "00p" => (0,0,0,1), "00m" => (0,0,0,-1),
        "10p" => (1,0,1,1), "10m" => (1,0,1,-1),
        "20p" => (2,0,0,1), "20m" => (2,0,0,-1),
        "11m" => (1,1,0,-1),
    )
    haskey(table, tag) || error("unsupported sector $tag")
    return table[tag]
end

array_digest(array) = bytes2hex(sha256(reinterpret(UInt8, vec(array))))

function basis_receipt(workspace, q1, q2, parity, ry)
    matches = filter(workspace.sectors) do sector
        sector.q1 == q1 && sector.q2 == q2 &&
        sector.parity == parity && sector.ry == ry
    end
    length(matches) == 1 || error("sector lookup failed")
    basis = only(matches).basis
    return (
        dim=basis.dim,
        szz=basis.szz,
        cfgr=array_digest(basis.cfgr),
        cffac=array_digest(basis.cffac),
        grel=array_digest(basis.grel),
        grsz=array_digest(basis.grsz),
    )
end

function build_receipt(nm, q1, q2, parity, ry)
    workspace = build_workspace(nm; sector_mode=:highest,
        highest_weights=((q1,q2,parity),), materialize_observables=false)
    return basis_receipt(workspace, q1, q2, parity, ry)
end

function main(args=ARGS)
    length(args) == 4 || error("NM SECTOR THREADS SHIM required")
    nm = parse(Int, args[1])
    sector = args[2]
    threads = parse(Int, args[3])
    shim = abspath(args[4])
    nm in 6:10 || error("NM must be between 6 and 10")
    threads >= 1 || error("THREADS must be positive")
    isfile(shim) || error("missing shim: $shim")
    q1, q2, parity, ry = sector_spec(sector)
    FuzzifiED.NumThreads = threads

    original = FuzzifiED.Libpath
    reference = build_receipt(nm, q1, q2, parity, ry)
    GC.gc()
    FuzzifiED.Libpath = shim
    candidate = build_receipt(nm, q1, q2, parity, ry)
    reference == candidate || error(
        "basis shim differs from baseline: reference=$reference candidate=$candidate",
    )
    @printf("basis_validation passed=true nm=%d sector=%s threads=%d dim=%d szz=%d cfgr=%s cffac=%s grel=%s grsz=%s\n",
        nm, sector, threads, candidate.dim, candidate.szz,
        candidate.cfgr, candidate.cffac, candidate.grel, candidate.grsz)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
