# Read-only checkpoint schema probe. Prepared for an existing Julia runtime.
# Not executed in this delivery: no usable local Julia was found.
# Usage: julia --startup-file=no probe_checkpoint_schema.jl RUN_DIR NEW_OUTPUT_TOML
using Serialization, SHA, TOML

length(ARGS)==2 || error("usage: RUN_DIR NEW_OUTPUT_TOML")
run=realpath(ARGS[1]);out=abspath(ARGS[2])
ispath(out) && error("refusing to overwrite output")

function describe(x, depth=0)
    d=Dict{String,Any}("julia_type"=>string(typeof(x)))
    if x isa AbstractArray
        d["kind"]="array";d["shape"]=collect(size(x));d["eltype"]=string(eltype(x))
        if length(x)<=16 && (eltype(x)<:Number || eltype(x)<:AbstractString)
            d["small_values"]=string.(collect(vec(x)))
        end
    elseif x isa NamedTuple || x isa AbstractDict
        d["kind"]="namedtuple_or_dict"
        d["keys"]=string.(collect(keys(x)))
        if depth<3
            d["fields"]=Dict(string(k)=>describe(x isa NamedTuple ? getproperty(x,k) : x[k],depth+1) for k in keys(x))
        end
    elseif x isa Tuple
        d["kind"]="tuple";d["length"]=length(x)
        if depth<3
            d["items"]=Dict(string(i)=>describe(x[i],depth+1) for i in eachindex(x))
        end
    elseif x===nothing
        d["kind"]="nothing"
    elseif x isa Number || x isa AbstractString || x isa Symbol
        d["kind"]="scalar";d["value"]=string(x)
    else
        d["kind"]="other";d["properties"]=string.(propertynames(x))
    end
    d
end

samples=["kk/calibration.ckpt","blocks/s0_s0_L2/result.ckpt",
         "kk/edges/s0_s0_L2_to_L1.ckpt","kk/edges/s1_s1_L2_to_L3.ckpt",
         "kk/projections/s0_s0_L2.ckpt"]
report=Dict{String,Any}("julia_version"=>string(VERSION),"records"=>Dict{String,Any}())
for name in samples
    directory=joinpath(run,name);payload=joinpath(directory,"payload.jls")
    if !isfile(payload)
        report["records"][name]=Dict("status"=>"not_present")
        continue
    end
    expected=first(split(strip(read(joinpath(directory,"sha256.txt"),String))))
    actual=bytes2hex(open(sha256,payload));actual==expected || error("payload SHA mismatch: $name")
    x=deserialize(payload)
    report["records"][name]=Dict("status"=>"loaded", "sha256"=>actual,"schema"=>describe(x))
end
open(io->TOML.print(io,report),out,"w")
println("SCHEMA_PROBE_DONE")
