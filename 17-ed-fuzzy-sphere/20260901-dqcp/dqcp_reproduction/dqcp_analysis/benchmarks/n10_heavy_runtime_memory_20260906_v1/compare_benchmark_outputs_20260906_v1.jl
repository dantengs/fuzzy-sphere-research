#!/usr/bin/env julia

include(joinpath(@__DIR__, "benchmark_contract_20260906_v1.jl"))
using .N10HeavyBenchmarkContract20260906V1
include(joinpath(@__DIR__, "..", "..", "dqcp_full_spectrum_kk_shard_20260905_v1.jl"))
using Serialization

function compare_cli_20260906_v1(args)
    values = Dict("reference" => "", "candidate" => "", "out" => "")
    for arg in args
        pair = split(startswith(arg, "--") ? arg[3:end] : "", '='; limit=2)
        length(pair) == 2 && haskey(values, pair[1]) || error("invalid comparison argument: $arg")
        values[pair[1]] = pair[2]
    end
    all(!isempty, values) || error("reference, candidate and out are required")
    reference = realpath(values["reference"])
    candidate = realpath(values["candidate"])
    reference != candidate || error("reference and candidate must differ")
    isdir(reference) && !islink(reference) || error("invalid reference root")
    isdir(candidate) && !islink(candidate) || error("invalid candidate root")
    out = normpath(abspath(values["out"]))
    ispath(out) && error("refuse existing comparison output")
    startswith(out, candidate * Base.Filesystem.path_separator) ||
        error("comparison output must be below candidate root")
    return (reference=reference, candidate=candidate, out=out)
end

function find_unique_20260906_v1(root, predicate)
    result = String[]
    for (directory, _, files) in walkdir(root)
        for file in files
            predicate(file) && push!(result, joinpath(directory, file))
        end
    end
    return sort(result)
end

function parse_fingerprint_20260906_v1(path)
    identity = nothing
    solver = nothing
    inputs = Dict{String,String}()
    for (index, line) in enumerate(eachline(path))
        index == 1 && continue
        fields = split(line, '\t'; keepempty=true)
        fields[1] == "identity" && (identity = fields)
        fields[1] == "solver" && (solver = fields)
        fields[1] == "input" && (inputs[fields[2]] = fields[3])
    end
    identity === nothing && error("missing identity record: $path")
    solver === nothing && error("missing solver record: $path")
    labels = identity[5]
    return (path=path, labels=labels, shard_id=identity[4], basis_dim=parse(Int, identity[6]),
        state_count=parse(Int, identity[7]), state_sha256=identity[8],
        e0=parse(Float64, solver[2]), ceiling=parse(Float64, solver[3]),
        ncv=parse(Int, solver[4]), nstates=parse(Int, solver[5]),
        eig_tol=parse(Float64, solver[6]), inputs=inputs)
end

function fingerprints_by_labels_20260906_v1(root)
    files = find_unique_20260906_v1(root, file -> startswith(file, "sector_ry") && endswith(file, "_fingerprint.tsv"))
    isempty(files) && error("no cache fingerprints below $root")
    parsed = parse_fingerprint_20260906_v1.(files)
    length(unique(row.labels for row in parsed)) == length(parsed) || error("duplicate fingerprint labels")
    return Dict(row.labels => row for row in parsed)
end

function payloads_by_labels_20260906_v1(root)
    files = find_unique_20260906_v1(root, file -> endswith(file, "_states.jls"))
    isempty(files) && error("no state caches below $root")
    result = Dict{String,Any}()
    for path in files
        payload = open(deserialize, path)
        labels = join(Tuple(values(payload.sector)), ',')
        haskey(result, labels) && error("duplicate state-cache labels")
        result[labels] = (path=path, payload=payload,
            levels=full_kk_normalize_levels_20260905_v1(payload))
    end
    return result
end

function compare_outputs_20260906_v1(opt)
    reference_fp = fingerprints_by_labels_20260906_v1(opt.reference)
    candidate_fp = fingerprints_by_labels_20260906_v1(opt.candidate)
    keys(reference_fp) == keys(candidate_fp) ||
        Set(keys(reference_fp)) == Set(keys(candidate_fp)) || error("sector fingerprint sets differ")
    reference_payload = payloads_by_labels_20260906_v1(opt.reference)
    candidate_payload = payloads_by_labels_20260906_v1(opt.candidate)
    sector_set = Set(keys(reference_fp))
    sector_set == Set(keys(reference_payload)) && sector_set == Set(keys(candidate_payload)) ||
        error("fingerprint/cache sector sets differ")
    rows = NamedTuple[]
    for labels in sort(collect(keys(reference_fp)))
        ref = reference_fp[labels]
        cand = candidate_fp[labels]
        ref.shard_id == cand.shard_id || error("shard mismatch for $labels")
        ref.basis_dim == cand.basis_dim || error("basis mismatch for $labels")
        ref.state_count == cand.state_count || error("state-count mismatch for $labels")
        ref.ncv == cand.ncv && ref.nstates == cand.nstates || error("solver window mismatch for $labels")
        isapprox(ref.e0, cand.e0; atol=1e-14, rtol=0) || error("e0 mismatch for $labels")
        isapprox(ref.ceiling, cand.ceiling; atol=1e-14, rtol=0) || error("ceiling mismatch for $labels")
        isapprox(ref.eig_tol, cand.eig_tol; atol=0, rtol=0) || error("eig_tol mismatch for $labels")
        required_inputs = ("physical_multiplet_membership", "shard_plan",
            "generator_summary_csv", "generator_coefficients_csv",
            "worker", "contract", "production_worker")
        for name in required_inputs
            reference_digest = get(ref.inputs, name, "")
            candidate_digest = get(cand.inputs, name, "")
            !isempty(reference_digest) && reference_digest == candidate_digest ||
                error("input fingerprint mismatch for $name, $labels")
        end
        ref_item = reference_payload[labels]
        cand_item = candidate_payload[labels]
        ref_item.payload.basis_dim == cand_item.payload.basis_dim &&
            ref_item.payload.basis_dim == ref.basis_dim ||
            error("payload basis identity mismatch")
        ref_labels = Tuple(values(ref_item.payload.sector))
        cand_labels = Tuple(values(cand_item.payload.sector))
        full_kk_validate_cache_identity_20260905_v1(
            ref_item.payload, 10, ref_labels, ref.basis_dim, ref_item.payload.v0)
        full_kk_validate_cache_identity_20260905_v1(
            cand_item.payload, 10, cand_labels, cand.basis_dim, cand_item.payload.v0)
        result = compare_level_sets(ref_item.levels, cand_item.levels;
            scalar_atol=1e-8, projector_atol=1e-6)
        result.pass || error("semantic comparison failed for $labels: $(result.reason), $(result.projector_error)")
        push!(rows, (labels=labels, basis_dim=ref.basis_dim, state_count=ref.state_count,
            projector_error=result.projector_error, reference_state_sha256=ref.state_sha256,
            candidate_state_sha256=cand.state_sha256,
            strict_cache_sha_equal=ref.state_sha256 == cand.state_sha256))
    end
    mkpath(dirname(opt.out))
    open(opt.out, "w") do io
        println(io, "schema\tlabels\tbasis_dim\tstate_count\tprojector_error\tstrict_cache_sha_equal\treference_state_sha256\tcandidate_state_sha256")
        for row in rows
            println(io, join((BENCHMARK_SCHEMA, row.labels, row.basis_dim, row.state_count,
                row.projector_error, row.strict_cache_sha_equal, row.reference_state_sha256,
                row.candidate_state_sha256), '\t'))
        end
    end
    open(joinpath(dirname(opt.out), "COMPARISON_PASS"), "w") do io
        println(io, BENCHMARK_SCHEMA)
        println(io, "reference=", opt.reference)
        println(io, "candidate=", opt.candidate)
    end
end

compare_outputs_20260906_v1(compare_cli_20260906_v1(ARGS))
