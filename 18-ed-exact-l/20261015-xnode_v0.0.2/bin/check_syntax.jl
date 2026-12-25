# No MPI import or execution: parse every shipped Julia source/entry/test.
root=dirname(@__DIR__)
function parsed_ok(x)
    x isa Expr || return true
    x.head in (:error,:incomplete) && return false
    all(parsed_ok,x.args)
end
for directory in ("src","bin","test")
    for filename in readdir(joinpath(root,directory);join=true)
        endswith(filename,".jl") || continue
        parsed_ok(Meta.parseall(read(filename,String);filename)) || error("syntax failure: $filename")
    end
end
println("SYNTAX_PASS")
