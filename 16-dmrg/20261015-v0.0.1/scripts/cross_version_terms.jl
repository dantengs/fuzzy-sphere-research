#!/usr/bin/env julia
# Local pure-term audit; exports the same direct model under each existing
# FuzzifiED environment without loading either DMRG or SO3lver.
#   julia --project=ENV scripts/cross_version_terms.jl OUTPUT.toml [N ...]
#   julia --project=ENV scripts/cross_version_terms.jl compare A.toml B.toml REPORT.toml
using FuzzifiED, TOML, SHA, Dates
const AUDIT_ROOT = normpath(joinpath(@__DIR__, ".."))
const BRIDGE_SOURCE = joinpath(AUDIT_ROOT, "src", "operator_bridge.jl")
include(BRIDGE_SOURCE)
digest(path) = bytes2hex(sha256(read(path)))

function export_terms(output, ns)
    report = Dict{String,Any}(
        "format_version" => 1, "julia_version" => string(VERSION),
        "fuzzified_version" => string(pkgversion(FuzzifiED)),
        "fuzzified_source" => pathof(FuzzifiED),
        "bridge_sha256" => digest(BRIDGE_SOURCE),
        "script_sha256" => digest(@__FILE__),
        "g" => 0.9, "pseudopotentials" => [1.0],
        "cases" => Dict{String,Any}(),
    )
    for n in ns
        model = build_model_terms(n, 0.9)
        operator_term_checks(model)
        operators = Dict{String,Any}()
        for name in (:Hden, :Hpair, :C2, :L2, :H)
            terms = canonical_terms(getproperty(model, name))
            rows = [Dict{String,Any}("cstr"=>collect(k),
                        "real"=>real(z), "imag"=>imag(z))
                    for (k,z) in sort!(collect(terms); by=first)]
            operators[String(name)] = rows
        end
        report["cases"]["N$n"] = Dict("N"=>n, "operators"=>operators)
    end
    mkpath(dirname(abspath(output)))
    open(output, "w") do io
        TOML.print(io, report; sorted=true)
    end
    println("EXPORTED version=$(pkgversion(FuzzifiED)) N=$ns output=$output")
end

function compare_exports(first_file, second_file, output; atol=1e-12)
    a, b = TOML.parsefile(first_file), TOML.parsefile(second_file)
    for key in ("format_version", "bridge_sha256", "script_sha256", "g", "pseudopotentials")
        a[key] == b[key] || error("Export identity differs: $key")
    end
    keys(a["cases"]) == keys(b["cases"]) || error("N coverage differs")
    report = Dict{String,Any}(
        "created_utc" => string(Dates.now(Dates.UTC)),
        "g" => a["g"], "pseudopotentials" => a["pseudopotentials"],
        "version_a" => a["fuzzified_version"], "version_b" => b["fuzzified_version"],
        "export_a" => abspath(first_file), "export_b" => abspath(second_file),
        "export_a_sha256" => digest(first_file), "export_b_sha256" => digest(second_file),
        "bridge_sha256" => a["bridge_sha256"], "script_sha256" => a["script_sha256"],
        "atol" => atol, "cases" => Dict{String,Any}(),
    )
    passed = true
    worst = 0.0
    unpack(rows) = Dict(Tuple(Int.(r["cstr"]))=>complex(r["real"],r["imag"]) for r in rows)
    for case in sort!(collect(keys(a["cases"])))
        ops_a, ops_b = a["cases"][case]["operators"], b["cases"][case]["operators"]
        keys(ops_a) == keys(ops_b) || error("Operator coverage differs")
        rows = Dict{String,Any}()
        for name in sort!(collect(keys(ops_a)))
            da, db = unpack(ops_a[name]), unpack(ops_b[name])
            err = maximum((abs(get(da,k,0im)-get(db,k,0im))
                           for k in union(keys(da),keys(db))); init=0.0)
            ok = err <= atol
            rows[name] = Dict("passed"=>ok, "max_abs_error"=>err,
                              "n_terms_a"=>length(da), "n_terms_b"=>length(db))
            passed &= ok
            worst = max(worst, err)
        end
        report["cases"][case] = rows
    end
    report["passed"] = passed
    report["max_abs_error"] = worst
    open(output,"w") do io
        TOML.print(io,report;sorted=true)
    end
    println("CROSS_VERSION passed=$passed max_abs_error=$worst output=$output")
    passed || error("Cross-version term comparison failed")
end

isempty(ARGS) && error("Provide export output, or compare A B REPORT")
if ARGS[1] == "compare"
    length(ARGS) == 4 || error("Usage: compare A.toml B.toml REPORT.toml")
    compare_exports(ARGS[2], ARGS[3], ARGS[4])
else
    ns = length(ARGS) == 1 ? [3,4] : parse.(Int, ARGS[2:end])
    export_terms(ARGS[1], ns)
end
