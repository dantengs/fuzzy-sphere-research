module Phase0Common

using Dates
using LinearAlgebra
using SHA

export env_int, env_float, output_dir, utc_now, write_json, write_component,
       extension_status, package_versions, cuda_memory_snapshot, memory_gate, eig_clusters,
       principal_sine, orthogonality, residuals, eigenvalue_error,
       repeat_metrics, json_safe

utc_now() = Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ")
env_int(name, default) = try parse(Int, get(ENV, name, string(default))) catch; default end
env_float(name, default) = try parse(Float64, get(ENV, name, string(default))) catch; default end
output_dir() = get(ENV, "PHASE0_OUTPUT", joinpath(@__DIR__, "..", "results", "adhoc"))

"A deliberately small JSON writer: no network-only JSON package is required."
function json_safe(x)
    x === nothing && return nothing
    x isa Symbol && return String(x)
    x isa VersionNumber && return string(x)
    x isa Exception && return sprint(showerror, x)
    (x isa AbstractString || x isa Bool || x isa Integer) && return x
    x isa AbstractFloat && return isfinite(x) ? x : string(x)
    x isa Complex && return Dict("real" => real(x), "imag" => imag(x))
    x isa Pair && return json_safe(last(x))
    x isa NamedTuple && return Dict(string(k) => json_safe(v) for (k, v) in pairs(x))
    x isa AbstractDict && return Dict(string(k) => json_safe(v) for (k, v) in x)
    (x isa AbstractArray || x isa Tuple) && return [json_safe(v) for v in x]
    return string(x)
end

function _json(x)
    x = json_safe(x)
    x === nothing && return "null"
    x isa Bool && return x ? "true" : "false"
    x isa Number && return string(x)
    x isa AbstractString && return "\"" * replace(x, "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\r" => "\\r", "\t" => "\\t") * "\""
    x isa AbstractVector && return "[" * join(_json.(x), ",") * "]"
    x isa AbstractDict && return "{" * join([_json(string(k)) * ":" * _json(v) for (k, v) in sort!(collect(x), by = p -> string(first(p)))], ",") * "}"
    error("unsupported JSON value $(typeof(x))")
end

function write_json(path::AbstractString, data)
    mkpath(dirname(path))
    open(path, "w") do io
        write(io, _json(data)); write(io, '\n')
    end
    return path
end

function write_component(gate::String; started_utc=utc_now(), command=get(ENV, "PHASE0_COMMAND", "direct Julia invocation"), environment=Dict(), metrics=Dict(), failures=String[], status=isempty(failures) ? "computed_unvalidated" : "failed")
    report = Dict("schema_version" => "phase0-component-v1", "status" => status,
        "gate" => gate, "started_utc" => started_utc, "command" => command,
        "environment" => environment, "metrics" => metrics, "failures" => failures)
    return write_json(joinpath(output_dir(), "gate_$(gate).json"), report)
end

extension_status(FuzzifiED) = Dict(
    "FuzzifiEDCUDAExt" => Base.get_extension(FuzzifiED, :FuzzifiEDCUDAExt) !== nothing,
    "FuzzifiEDSparseArraysExt" => Base.get_extension(FuzzifiED, :FuzzifiEDSparseArraysExt) !== nothing,
    "FuzzifiEDKrylovKitExt" => Base.get_extension(FuzzifiED, :FuzzifiEDKrylovKitExt) !== nothing)

function package_versions(names)
    out = Dict{String,Any}("julia" => string(VERSION))
    deps = Base.loaded_modules
    for name in names
        found = [mod for (pkg, mod) in deps if pkg.name == name]
        out[name] = isempty(found) ? "not_loaded" : string(Base.pkgversion(first(found)))
    end
    return out
end

"Return raw device-memory facts using public APIs where possible."
function cuda_memory_snapshot(CUDA)
    dev = CUDA.device()
    total = try
        Int(CUDA.total_memory())
    catch
        Int(CUDA.totalmem(dev))
    end
    available = try
        Int(CUDA.available_memory())
    catch
        info = CUDA.Mem.info()
        Int(first(info))
    end
    return Dict(
        "total_bytes" => total,
        "available_bytes" => available,
        "used_bytes" => max(0, total - available),
        "total_gib" => total / 2.0^30,
        "available_gib" => available / 2.0^30,
        "used_gib" => max(0, total - available) / 2.0^30,
    )
end

"Fail closed; baseline use plus the estimate must fit the selected cap."
function memory_gate(estimated_bytes::Integer; current_used_bytes::Integer=0,
                     default_gib=7.2, diagnostic_gib=8.4, diagnostic=false)
    estimated_bytes >= 0 || error("estimated_bytes must be nonnegative")
    current_used_bytes >= 0 || error("current_used_bytes must be nonnegative")
    limit = floor(Int, (diagnostic ? diagnostic_gib : default_gib) * 2.0^30)
    projected = Base.checked_add(Int(estimated_bytes), Int(current_used_bytes))
    return Dict("estimated_bytes" => estimated_bytes, "estimated_gib" => estimated_bytes / 2.0^30,
        "baseline_used_bytes" => current_used_bytes, "baseline_used_gib" => current_used_bytes / 2.0^30,
        "projected_total_used_bytes" => projected, "projected_total_used_gib" => projected / 2.0^30,
        "default_limit_gib" => default_gib, "diagnostic_max_gib" => diagnostic_gib,
        "selected_limit_gib" => limit / 2.0^30, "diagnostic_authorized" => diagnostic,
        "pass" => projected <= limit)
end

function eig_clusters(values::AbstractVector; atol=1e-8, rtol=1e-8)
    isempty(values) && return UnitRange{Int}[]
    ranges = UnitRange{Int}[]; first_i = 1
    for i in 2:length(values)
        if abs(values[i] - values[i - 1]) > max(atol, rtol * max(1.0, abs(values[i]), abs(values[i - 1])))
            push!(ranges, first_i:(i - 1)); first_i = i
        end
    end
    push!(ranges, first_i:length(values)); ranges
end

function principal_sine(U::AbstractMatrix, V::AbstractMatrix)
    size(U, 2) == size(V, 2) || return Inf
    size(U, 1) == size(V, 1) || return Inf
    size(U, 2) == 0 && return 0.0
    k = size(U, 2)
    Qu = Matrix(qr(U).Q[:, 1:k])
    Qv = Matrix(qr(V).Q[:, 1:k])
    minimum(svdvals(U)) > eps(real(float(one(eltype(U))))) || return Inf
    minimum(svdvals(V)) > eps(real(float(one(eltype(V))))) || return Inf
    sigma_min = clamp(minimum(svdvals(adjoint(Qu) * Qv)), 0.0, 1.0)
    return sqrt(max(0.0, 1.0 - sigma_min^2))
end
orthogonality(V::AbstractMatrix) = opnorm(adjoint(V) * V - I, 2)
residuals(A, vals, V) = [norm(A * view(V, :, j) - vals[j] * view(V, :, j)) for j in eachindex(vals)]
eigenvalue_error(reference, candidate) = maximum(abs.(reference .- candidate) ./ max.(1.0, abs.(reference)))

function repeat_metrics(values::Vector{<:AbstractVector}, vectors::Vector{<:AbstractMatrix})
    length(values) == length(vectors) || error("repeat values/vectors mismatch")
    length(values) < 2 && return Dict("eigenvalue_spread" => 0.0, "projector_sine" => 0.0)
    spread = maximum(abs.(reduce(hcat, values) .- values[1]))
    psine = maximum(principal_sine(vectors[1], V) for V in vectors[2:end])
    return Dict("eigenvalue_spread" => spread, "projector_sine" => psine)
end

end # module
