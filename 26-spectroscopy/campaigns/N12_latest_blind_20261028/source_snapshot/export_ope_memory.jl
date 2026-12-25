# blind_pd_pipeline v0.2.0 — cluster-side exporter of fullQ insertion-operator edges (read-only)
#
# Input : <fullQ dir> = .../Tcc_XY_Missing_20261017/fullQ/N<n>   (edges/fullQ_<sector>_<insertion>_r<rank>.ckpt)
# Output: <out>/ope_meta.json and <out>/ope_edges/<name>.f64  (parts p=1..P of overlaps[p][nt, ns], Float64 LE col-major)
# overlaps[p][t, j] = reduced <target raw state t of block (sector, L=rank) || O_p^(rank) || source KK mode j>
# Usage: julia --startup-file=no export_ope_edges.jl <fullQ dir> <out>
using Serialization, SHA, Base64
const MEMORY_FILES=Dict{String,Vector{UInt8}}()
function load(p)
        b=read(joinpath(p,"payload.jls")); expected=strip(read(joinpath(p,"sha256.txt"),String))
        bytes2hex(sha256(b))==expected || error("checkpoint SHA mismatch: "*p)
        deserialize(IOBuffer(b))
    end
jesc(s) = replace(string(s), "\\" => "\\\\", "\"" => "\\\"")
function jw(io, x)
    if x === nothing; print(io, "null")
    elseif x isa Bool; print(io, x ? "true" : "false")
    elseif x isa Integer; print(io, x)
    elseif x isa AbstractFloat; isfinite(x) ? print(io, repr(Float64(x))) : print(io, "null")
    elseif x isa AbstractString; print(io, "\"", jesc(x), "\"")
    elseif x isa AbstractDict
        print(io, "{"); f = true
        for (k, v) in x; f || print(io, ","); f = false; print(io, "\"", jesc(k), "\":"); jw(io, v); end; print(io, "}")
    elseif x isa NamedTuple; jw(io, Dict(string(k) => getfield(x, k) for k in keys(x)))
    elseif x isa AbstractVector || x isa Tuple
        print(io, "["); for (i, v) in enumerate(x); i > 1 && print(io, ","); jw(io, v); end; print(io, "]")
    else; print(io, "\"", jesc(repr(x)), "\""); end
end
function main(src, out)
    E = Any[]
    for f in sort(readdir(joinpath(src, "edges")))
        endswith(f, ".ckpt") || continue
        x = load(joinpath(src, "edges", f)); name = replace(f, ".ckpt" => "")
        nt, ns = size(x.overlaps[1])
        bin = joinpath(out, "ope_edges", name * ".f64")
        io=IOBuffer();for M in x.overlaps;write(io,Float64.(M));end;MEMORY_FILES[bin]=take!(io)
        push!(E, Dict("name" => name, "parts" => length(x.overlaps), "nt" => nt, "ns" => ns, "scols" => x.scols,
                      "identity" => x.identity, "bin" => "ope_edges/" * name * ".f64",
                      "bin_sha256" => bytes2hex(sha256(MEMORY_FILES[bin])),
                      "ckpt_sha" => strip(read(joinpath(src, "edges", f, "sha256.txt"), String))))
    end
    meta = Dict("exporter" => "blind_pd_pipeline/export_ope_edges v0.2.0", "source_dir" => src, "edges" => E)
    for g in ("run_manifest.toml", "validation.json", "export_verification.toml")
        p = joinpath(src, g); isfile(p) && (meta[g * "_sha256"] = bytes2hex(open(sha256, p)))
    end
    io=IOBuffer();jw(io,meta);MEMORY_FILES[joinpath(out,"ope_meta.json")]=take!(io)
    println(stderr, "exported ", length(E), " ope edges -> ", out)
end
main(ARGS[1], ARGS[2])
println(stdout, "BLIND_EXPORT_V1")
for path in sort(collect(keys(MEMORY_FILES)))
    data=MEMORY_FILES[path];name=relpath(path,ARGS[2])
    println(stdout,"FILE\t",base64encode(name),"\t",length(data),"\t",bytes2hex(sha256(data)))
    write(stdout,data);write(stdout,UInt8(10))
end
println(stdout,"END")
