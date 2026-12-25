#!/usr/bin/env julia
# Recompute the writer's canonical digest of the complete embedded identity.
# This intentionally reads only the bounded TOML header.  The Python shard gate
# separately verifies the full data SHA256 and expected physical/source fields;
# the eventual native loader reconstructs and validates every state.
using SHA
using TOML

const MAGIC = "O5FITZEC1\n"
const HEADER_LIMIT = 1024 * 1024

canonical(value) = sprint(io -> TOML.print(io, value; sorted=true))
identity_digest(value) = bytes2hex(sha256(canonical(value)))

function verify(path)
    isfile(path) && !islink(path) || error("invalid cache data file: $path")
    marker = path * ".complete.sha256"
    isfile(marker) && !islink(marker) || error("invalid cache completion marker: $marker")
    header = open(path, "r") do io
        String(read(io, ncodeunits(MAGIC))) == MAGIC || error("invalid cache magic")
        length_header = read(io, UInt64)
        0 < length_header <= HEADER_LIMIT && length_header <= filesize(path) ||
            error("invalid cache header length")
        TOML.parse(String(read(io, Int(length_header))))
    end
    Set(keys(header)) == Set(("identity", "diagnostics", "amplitude_type")) ||
        error("unexpected cache header schema")
    digest = identity_digest(header["identity"])
    parts = split(strip(read(marker, String)))
    length(parts) == 3 && occursin(r"^[0-9a-f]{64}$", parts[3]) ||
        error("malformed cache marker")
    parts[3] == digest || error("embedded identity digest does not match marker")
    endswith(basename(path), "_$(digest).fitzec") ||
        error("embedded identity digest does not match filename")
    println("identity_digest_verified=true digest=$digest path=$(abspath(path))")
end

isempty(ARGS) && error("usage: verify_fitzpatrick_cache_identity.jl CACHE [CACHE ...]")
foreach(verify, ARGS)
