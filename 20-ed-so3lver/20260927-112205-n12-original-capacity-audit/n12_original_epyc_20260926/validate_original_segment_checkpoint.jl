#!/usr/bin/env julia
# Read-only, fresh-process validation of the independent EPYC N12 basis.
using FuzzifiED
using FuzzifiED.SO3lver
using Serialization
using SHA
using Printf

FuzzifiED.ElementType = Float64
const PACKAGE_PATH = "/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl"
const PACKAGE_SHA = "5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
const SEG_SHA = "a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6"
const COMP_SHA = "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const RUNNER_SHA = "83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const HELPER_SHA = "3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75"
const PAYLOAD_SHA = "ed245f1c01a174397aaaddfb1e1b321656d8f18a240ff708f957aa4cdcb44df8"

sha_file(path) = open(io -> bytes2hex(sha256(io)), path)
function source_tree_sha(root)
    files = String[]
    for (dir, _, names) in walkdir(root)
        append!(files, joinpath(dir, name) for name in names if endswith(name, ".jl"))
    end
    sort!(files)
    bytes2hex(sha256(join((relpath(f, root) * ":" * sha_file(f) for f in files), "\n")))
end

function sector_counts(nm)
    weights = [2i - (nm-1) for i=0:nm-1]
    counts = Vector{Dict{Int,Int}}(undef, nm+1)
    for k=0:nm
        dp = [Dict{Int,Int}() for _=0:k]
        dp[1][0] = 1
        for (orb, m) in enumerate(weights)
            for j=min(orb,k):-1:1
                for (q, c) in dp[j]
                    dp[j+1][q+m] = get(dp[j+1], q+m, 0) + c
                end
            end
        end
        counts[k+1] = dp[k+1]
    end
    [sum(c * get(counts[k+1], -q, 0) for (q,c) in counts[k+1]) for k=0:nm]
end

function main(args=ARGS)
    length(args) == 2 || error("Usage: validate_original_segment_checkpoint.jl CHECKPOINT OUTPUT_TSV")
    checkpoint, output = abspath.(args)
    ispath(output) && error("Validation receipt already exists")
    target_src = dirname(pathof(FuzzifiED))
    dirname(target_src) == PACKAGE_PATH || error("Loaded package path differs from frozen production")
    source_tree_sha(target_src) == PACKAGE_SHA || error("Production package source-tree SHA mismatch")
    core = joinpath(target_src, "so3lver", "core")
    sha_file(joinpath(core, "seg_operator.jl")) == SEG_SHA || error("Segment operator SHA mismatch")
    sha_file(joinpath(core, "comp_operator.jl")) == COMP_SHA || error("Composite operator SHA mismatch")
    data, sidecar = joinpath(checkpoint, "payload.jls"), joinpath(checkpoint, "sha256.txt")
    isfile(data) && isfile(sidecar) || error("Incomplete checkpoint")
    filesize(data) == 49340348110 || error("Payload byte length differs from Job3033")
    sha_file(data) == strip(read(sidecar, String)) == PAYLOAD_SHA || error("Payload SHA mismatch")
    t0 = time()
    saved = open(deserialize, data)
    saved isa NamedTuple && haskey(saved, :meta) && haskey(saved, :spaces) &&
        haskey(saved, :sector_fock_dims) || error("Invalid checkpoint payload")
    expected = (format="zhou-so5-n12-resource-segments-v1", nm=12,
                package_mode="original", package_sha=PACKAGE_SHA,
                runner_sha=RUNNER_SHA, helper_sha=HELPER_SHA,
                julia_version=string(VERSION), element_type="Float64",
                nst_max="all_zero_full")
    saved.meta == expected || error("Segment checkpoint metadata mismatch")
    saved.sector_fock_dims == sector_counts(12) || error("Fock sector counts mismatch")
    spaces = saved.spaces
    length(spaces) == 3 || error("Expected three complete segment spaces")
    expected_sec = stack([[ne, ((12+1)*ne) % 2, 0] for ne=0:24])
    totals = Int[]
    for sp in spaces
        sp isa SegSpace{Float64} || error("Unexpected segment type")
        sp.sec == expected_sec || error("Incomplete sector table")
        length(sp.bs) == 25 && length(sp.sts) == 25 &&
            length(sp.l_rng) == 25 && length(sp.ptr_st) == 25 ||
            error("Incomplete per-sector basis")
        for i=1:25
            length(sp.ptr_st[i]) == length(sp.l_rng[i])+1 || error("Pointer length mismatch")
            issorted(sp.ptr_st[i]) || error("Nonmonotone pointers")
            size(sp.sts[i], 2) == sp.ptr_st[i][end]-sp.ptr_st[i][1] ||
                error("Segment state-column mismatch")
        end
        push!(totals, sum(sp.ptr_st[i][end]-sp.ptr_st[i][1] for i=1:25))
    end
    totals == [32482, 54839, 28257] || error("Segment group dimension mismatch: $totals")
    outdir = dirname(output)
    mkpath(outdir)
    temp = output * ".pending-$(getpid())"
    try
        open(temp, "w") do io
            println(io, "status\tOK")
            println(io, "N\t12")
            println(io, "package_source_tree_sha256\t$PACKAGE_SHA")
            println(io, "payload_sha256\t$PAYLOAD_SHA")
            println(io, "payload_bytes\t$(filesize(data))")
            println(io, "group_dimensions\t$(join(totals, ','))")
            println(io, "fock_sector_count\t$(length(saved.sector_fock_dims))")
            println(io, "segment_sector_columns\t$(size(spaces[1].sec, 2))")
            @printf(io, "deserialize_validate_wall_s\t%.6f\n", time()-t0)
            println(io, "validator_sha256\t$(sha_file(@__FILE__))")
        end
        mv(temp, output)
    finally
        ispath(temp) && rm(temp; force=true)
    end
    println("ORIGINAL_EPYC_SEGMENT_CHECKPOINT_VALIDATED payload_sha=$PAYLOAD_SHA dims=$(join(totals, ','))")
end
main()
