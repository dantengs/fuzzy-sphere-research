#!/usr/bin/env julia
# Read-only compatibility audit for reusing a segment-space checkpoint with a
# different FuzzifiED operator package. Never rewrites the segment checkpoint.
using FuzzifiED
using FuzzifiED.SO3lver
using Serialization
using SHA
using TOML

const FORMAT = "zhou-so5-segment-cross-package-witness-v1"
const SEG_FORMAT = "zhou-so5-n12-resource-segments-v1"
const RUNNER_SHA = "83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const C2_HELPER_SHA = "3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75"
const ALLOWED_CHANGED = Set(["so3lver/core/seg_operator.jl", "so3lver/core/comp_operator.jl"])

sha_file(path) = open(io -> bytes2hex(sha256(io)), path)

function jl_hashes(root)
    isdir(root) || error("Missing package source: $root")
    files = Dict{String,String}()
    for (dir, _, names) in walkdir(root), name in names
        endswith(name, ".jl") || continue
        path = joinpath(dir, name)
        files[replace(relpath(path, root), '\\' => '/')] = sha_file(path)
    end
    files
end

function tree_sha(files)
    keys_sorted = sort!(collect(keys(files)))
    bytes2hex(sha256(join((key * ":" * files[key] for key in keys_sorted), "\n")))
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

function validate_spaces(spaces, nm)
    length(spaces) == 3 || error("Missing one of the three group segment spaces")
    expected_sec = stack([[ne, ((nm+1)*ne) % 2, 0] for ne=0:2nm])
    totals = Int[]
    for (sx, sp) in enumerate(spaces)
        sp isa SegSpace{Float64} || error("Wrong serialized SegSpace type for group $(sx-1)")
        sp.sec == expected_sec || error("Incomplete or changed sector table")
        length(sp.bs) == 2nm+1 && length(sp.sts) == 2nm+1 &&
            length(sp.l_rng) == 2nm+1 && length(sp.ptr_st) == 2nm+1 ||
            error("Incomplete segment basis layout")
        for i=1:2nm+1
            length(sp.ptr_st[i]) == length(sp.l_rng[i])+1 || error("Pointer count mismatch")
            issorted(sp.ptr_st[i]) || error("Nonmonotone segment pointers")
            size(sp.sts[i], 2) == sp.ptr_st[i][end]-sp.ptr_st[i][1] ||
                error("Segment basis column count mismatch")
        end
        push!(totals, sp.ptr_st[end][end]-1)
    end
    totals
end

function write_atomic_witness(outdir, report)
    ispath(outdir) && error("Witness output already exists: $outdir")
    mkpath(dirname(outdir))
    tmp = mktempdir(dirname(outdir); prefix=".pending-witness-")
    try
        data = joinpath(tmp, "witness.toml")
        open(io -> TOML.print(io, report; sorted=true), data, "w")
        write(joinpath(tmp, "sha256.txt"), sha_file(data) * "\n")
        mv(tmp, outdir)
    finally
        ispath(tmp) && rm(tmp; recursive=true, force=true)
    end
end

function main(args=ARGS)
    length(args) == 8 || error("Usage: n12_segment_compat_witness.jl SEG_CKPT OLD_PACKAGE TARGET_PACKAGE OLD_TREE_SHA TARGET_TREE_SHA SEG_PAYLOAD_SHA CHANGED_JL_CSV OUTPUT_DIR")
    checkpoint, oldpkg, targetpkg, old_expected, target_expected,
        segment_expected, changed_csv, outdir = args
    oldsrc = abspath(joinpath(oldpkg, "src"))
    targetsrc = abspath(joinpath(targetpkg, "src"))
    normpath(dirname(pathof(FuzzifiED))) == normpath(targetsrc) ||
        error("Loaded FuzzifiED package is not the target source")
    old = jl_hashes(oldsrc)
    target = jl_hashes(targetsrc)
    Set(keys(old)) == Set(keys(target)) || error("Package .jl source file sets differ")
    old_sha, target_sha = tree_sha(old), tree_sha(target)
    old_sha == old_expected || error("Old package source-tree SHA mismatch")
    target_sha == target_expected || error("Target package source-tree SHA mismatch")
    changed = sort!([key for key in keys(old) if old[key] != target[key]])
    expected_changed = sort!(filter(x -> !isempty(x), strip.(split(changed_csv, ','))))
    changed == expected_changed || error("Source difference differs from approved exact list: $changed")
    all(key in ALLOWED_CHANGED for key in changed) || error("Segment-relevant .jl source differs")
    isempty(changed) && error("Cross-package witness requested for identical source trees")

    data = joinpath(checkpoint, "payload.jls")
    digest = joinpath(checkpoint, "sha256.txt")
    isfile(data) && isfile(digest) || error("Incomplete original segment checkpoint")
    payload_sha = sha_file(data)
    payload_sha == segment_expected && payload_sha == strip(read(digest, String)) ||
        error("Original segment payload SHA mismatch")
    saved = open(deserialize, data)
    saved isa NamedTuple && haskey(saved, :meta) && haskey(saved, :spaces) &&
        haskey(saved, :sector_fock_dims) || error("Invalid segment payload")
    meta = saved.meta
    meta.format == SEG_FORMAT && meta.nm in (4,6,12) &&
        meta.package_mode == "tiled" && meta.package_sha == old_sha &&
        meta.runner_sha == RUNNER_SHA && meta.helper_sha == C2_HELPER_SHA &&
        meta.julia_version == string(VERSION) && meta.element_type == "Float64" &&
        meta.nst_max == "all_zero_full" || error("Original segment metadata mismatch")
    saved.sector_fock_dims == sector_counts(meta.nm) || error("Fock sector counts mismatch")
    group_dims = validate_spaces(saved.spaces, meta.nm)
    report = Dict{String,Any}(
        "format" => FORMAT,
        "N" => meta.nm,
        "julia_version" => string(VERSION),
        "checkpoint_path" => abspath(checkpoint),
        "segment_payload_sha256" => payload_sha,
        "old_package_source_tree_sha256" => old_sha,
        "target_package_source_tree_sha256" => target_sha,
        "old_package_path" => abspath(oldpkg),
        "target_package_path" => abspath(targetpkg),
        "source_file_count" => length(old),
        "changed_jl_files" => changed,
        "unchanged_jl_file_count" => length(old)-length(changed),
        "segment_space_field_names" => collect(string.(fieldnames(SegSpace{Float64}))),
        "segment_group_dimensions" => group_dims,
        "segment_sector_columns" => size(saved.spaces[1].sec, 2),
        "neutral_even_Ne_count" => length(saved.sector_fock_dims),
        "space_summarysize_bytes" => Base.summarysize(saved.spaces),
        "runner_sha256" => meta.runner_sha,
        "c2_helper_sha256" => meta.helper_sha,
        "witness_script_sha256" => sha_file(@__FILE__),
    )
    write_atomic_witness(abspath(outdir), report)
    println("WITNESS_OK N=$(meta.nm) payload_sha=$payload_sha target_tree_sha=$target_sha changed=$(join(changed, ',')) witness_sha=$(sha_file(joinpath(outdir, "witness.toml")))")
end

main()
