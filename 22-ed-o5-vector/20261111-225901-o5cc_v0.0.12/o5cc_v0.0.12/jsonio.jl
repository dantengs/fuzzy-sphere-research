# Minimal JSON writer (the frozen runtime has no JSON package).  Non-finite floats are written as
# NaN / Infinity / -Infinity, which Python's json module reads back.
function to_json(io::IO, x)
    if x === nothing
        print(io, "null")
    elseif x isa Bool
        print(io, x ? "true" : "false")
    elseif x isa Integer
        print(io, x)
    elseif x isa AbstractFloat
        isnan(x) ? print(io, "NaN") : isinf(x) ? print(io, x > 0 ? "Infinity" : "-Infinity") : print(io, repr(Float64(x)))
    elseif x isa AbstractString || x isa Symbol
        s = string(x); print(io, '"')
        for c in s
            c == '"' ? print(io, "\\\"") : c == '\\' ? print(io, "\\\\") : c == '\n' ? print(io, "\\n") :
            c < ' ' ? print(io, "\\u", string(UInt16(c); base=16, pad=4)) : print(io, c)
        end
        print(io, '"')
    elseif x isa AbstractDict
        print(io, '{'); first = true
        for k in sort!(collect(keys(x)); by=string)
            first || print(io, ','); first = false
            to_json(io, string(k)); print(io, ':'); to_json(io, x[k])
        end
        print(io, '}')
    elseif x isa NamedTuple
        to_json(io, Dict(string(k) => v for (k, v) in pairs(x)))
    elseif x isa Tuple || x isa AbstractVector
        print(io, '['); for (i, v) in enumerate(x); i > 1 && print(io, ','); to_json(io, v); end; print(io, ']')
    elseif x isa AbstractMatrix
        to_json(io, [x[i, :] for i in axes(x, 1)])
    else
        to_json(io, string(x))
    end
end
to_json(x) = sprint(to_json, x)
function write_json(path, x)
    tmp = path * ".tmp"; open(io -> to_json(io, x), tmp, "w"); mv(tmp, path; force=true)
    open(io -> println(io, bytes2hex(sha256(read(path)))), path * ".sha256", "w")
end

"""Channel -> integer block dimension for one N from o5_v0.0.7/dimensions.json (flat format)."""
function JSONIO_parse_dims(path, n)
    text = read(path, String)
    m = match(Regex("\"$n\"\\s*:\\s*\\{([^}]*)\\}"), text); m === nothing && error("no dimensions for N=$n")
    Dict(String(k.captures[1]) => parse(Int, k.captures[2]) for k in eachmatch(r"\"(\w+)\"\s*:\s*(\d+)", m.captures[1]))
end
