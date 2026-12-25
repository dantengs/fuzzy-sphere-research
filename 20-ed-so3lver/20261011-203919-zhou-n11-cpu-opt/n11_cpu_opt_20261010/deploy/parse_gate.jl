# Fail before expensive numerical work if any deployed Julia source cannot parse.
using SHA,TOML
length(ARGS)==2||error("parse_gate.jl ROOT RECEIPT")
root,out=abspath.(ARGS);hashes=Dict{String,String}()
function check(ex,path)
    ex isa Expr||return
    ex.head in (:error,:incomplete)&&error("Julia parse rejected $path: $ex")
    for arg in ex.args;check(arg,path);end
end
for dir in ("production","reference","migration","benchmark","review","audit","deploy")
    for (base,_,files) in walkdir(joinpath(root,dir)),name in files
        endswith(name,".jl")||continue
        p=joinpath(base,name);data=read(p,String)
        check(Meta.parseall(data;filename=p),p)
        hashes[replace(relpath(p,root),'\\'=>'/')]=bytes2hex(sha256(data))
    end
end
open(out,"w") do io;TOML.print(io,Dict("status"=>"all_deployed_Julia_sources_parse","file_sha256"=>hashes);sorted=true);end
println("JULIA_PARSE_GATE_PASS files=",length(hashes))
