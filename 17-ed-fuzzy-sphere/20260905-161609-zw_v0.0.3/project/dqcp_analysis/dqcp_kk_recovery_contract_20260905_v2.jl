#!/usr/bin/env julia

# Recovery-only extensions for the 2026-09-05 N=10 wave-3 rerun.  The v1 SHA
# helper was already streaming; v2 spells out the incremental context and
# fixed buffer so the memory bound is visible in this recovery source.  The
# failed run itself was caused by parsing GNU sha256sum output as a generic
# two-field line, not by whole-file hashing.

isdefined(@__MODULE__, :DQCP_KK_MODEL_ID_20260905) ||
    include(joinpath(@__DIR__, "dqcp_kk_cache_contract_20260905.jl"))

const DQCP_KK_RECOVERY_BATCH_ID_20260905_V2 =
    "clusterseu_20260905_dqcp_kk_n10_wave3_recovery_v2"
const DQCP_KK_RECOVERY_ROOT_20260905_V2 =
    "clusterseu_prod_20260905_kk_n10_cached_projected_ope_v2"
const DQCP_KK_SHA256SUM_FORMAT_20260905_V2 = "gnu_sha256sum_text_or_binary_v1"
const DQCP_KK_CACHE_CONFIG_RELATIVE_20260905_V2 =
    "dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv"

"""
Parse one GNU sha256sum output line.

Accepted forms are exactly `64hex␠␠basename` (text indicator) and
`64hex␠*basename` (binary indicator).  Scientific manifest names are limited
to simple portable basenames; whitespace, absolute, parent and nested paths
are rejected rather than normalized.
"""
function parse_gnu_sha256sum_line_20260905_v2(line::AbstractString)
    match_row = match(r"^([0-9a-f]{64}) ([ *])([A-Za-z0-9][A-Za-z0-9._-]*)$", line)
    match_row === nothing && error("malformed GNU sha256sum line")
    hash_value, indicator, filename = match_row.captures
    is_sha256_20260905(hash_value) || error("invalid SHA-256")
    isabspath(filename) && error("manifest filename may not be absolute")
    basename(filename) == filename && normpath(filename) == filename ||
        error("manifest filename must be a normalized basename")
    filename in (".", "..") && error("manifest filename may not be dot or parent")
    return (
        sha256=hash_value,
        mode=indicator == "*" ? "binary" : "text",
        filename=filename,
    )
end

function parse_gnu_sha256sum_manifest_20260905_v2(
    path::AbstractString; expected_names=nothing, allow_binary=false,
)
    isfile(path) && !islink(path) || error("missing/symlink SHA-256 manifest: $path")
    filesize(path) <= 64 * 1024 || error("SHA-256 manifest exceeds 64 KiB safety cap")
    result = Dict{String, String}()
    names_in_order = String[]
    open(path, "r") do io
        while !eof(io)
            raw_line = readuntil(io, UInt8('\n'); keep=true)
            !isempty(raw_line) && last(raw_line) == UInt8('\n') ||
                error("SHA-256 manifest line lacks canonical LF terminator")
            pop!(raw_line)
            any(byte -> byte in (UInt8('\r'), UInt8('\t'), UInt8(0)), raw_line) &&
                error("SHA-256 manifest contains a forbidden control byte")
            line = try
                String(raw_line)
            catch
                error("SHA-256 manifest line is not valid UTF-8")
            end
            parsed = parse_gnu_sha256sum_line_20260905_v2(line)
            allow_binary || parsed.mode == "text" ||
                error("canonical scientific manifest requires GNU text indicator")
            haskey(result, parsed.filename) &&
                error("duplicate manifest filename $(parsed.filename)")
            result[parsed.filename] = parsed.sha256
            push!(names_in_order, parsed.filename)
        end
    end
    !isempty(names_in_order) || error("empty SHA-256 manifest: $path")
    expected_names === nothing || names_in_order == collect(expected_names) ||
        error("SHA-256 manifest filename set/order mismatch")
    return result
end

function sha256_file_streaming_20260905_v2(path::AbstractString; buffer_bytes=64 * 1024)
    isfile(path) && !islink(path) || error("missing/symlink hash input: $path")
    buffer_bytes > 0 || error("SHA-256 buffer must be positive")
    context = SHA.SHA2_256_CTX()
    buffer = Vector{UInt8}(undef, buffer_bytes)
    open(path, "r") do io
        while !eof(io)
            count = readbytes!(io, buffer, length(buffer))
            count > 0 || error("zero-byte read before EOF while hashing $path")
            SHA.update!(context, buffer, count)
        end
    end
    return bytes2hex(SHA.digest!(context))
end

function deployment_manifest_entry_sha256_20260905_v2(
    manifest_path::AbstractString, relative_path::AbstractString,
)
    isfile(manifest_path) && !islink(manifest_path) ||
        error("missing/symlink deployment manifest")
    filesize(manifest_path) <= 1024 * 1024 ||
        error("deployment manifest exceeds 1 MiB safety cap")
    occursin(r"^[A-Za-z0-9][A-Za-z0-9._/-]*$", relative_path) ||
        error("invalid requested deployment path")
    parts = split(relative_path, '/')
    all(part -> !isempty(part) && part ∉ (".", ".."), parts) ||
        error("deployment path is not normalized relative")
    found = String[]
    open(manifest_path, "r") do io
        while !eof(io)
            raw_line = readuntil(io, UInt8('\n'); keep=true)
            !isempty(raw_line) && last(raw_line) == UInt8('\n') ||
                error("deployment manifest line lacks LF")
            pop!(raw_line)
            any(byte -> byte in (UInt8('\r'), UInt8('\t'), UInt8(0)), raw_line) &&
                error("deployment manifest contains a forbidden control byte")
            line = String(raw_line)
            row = match(r"^([0-9a-f]{64})  ([A-Za-z0-9][A-Za-z0-9._/-]*)$", line)
            row === nothing && error("malformed deployment-manifest line")
            name = row.captures[2]
            name_parts = split(name, '/')
            all(part -> !isempty(part) && part ∉ (".", ".."), name_parts) ||
                error("deployment manifest contains a path trick")
            name == relative_path && push!(found, row.captures[1])
        end
    end
    length(found) == 1 || error("deployment manifest must contain cache config exactly once")
    return only(found)
end

function validate_bound_cache_config_20260905_v2(
    cache_config::AbstractString, project_dir::AbstractString,
    deployment_manifest::AbstractString,
)
    expected = normpath(joinpath(abspath(project_dir), split(
        DQCP_KK_CACHE_CONFIG_RELATIVE_20260905_V2, '/',
    )...))
    normpath(abspath(cache_config)) == expected ||
        error("cache config path is outside the recovery allowlist")
    isfile(expected) && !islink(expected) || error("missing/symlink bound cache config")
    actual = sha256_file_streaming_20260905_v2(expected)
    listed = deployment_manifest_entry_sha256_20260905_v2(
        deployment_manifest, DQCP_KK_CACHE_CONFIG_RELATIVE_20260905_V2,
    )
    actual == listed || error("cache config digest differs from deployment manifest")
    return actual
end
