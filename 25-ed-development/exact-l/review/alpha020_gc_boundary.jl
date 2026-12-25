using LinearAlgebra,TOML
include(joinpath(ARGS[1],"experiments","n8_pipeline.jl"))
function probe(N,mode,out)
    mkpath(out);BLAS.set_num_threads(1)
    prepare,_=model_preparation("dqcp",N);spaces=Dict{String,Any}();records=Dict{String,Any}()
    for (name,L,vector) in (("scalar",0,false),("descendant",1,false),("stress",2,false),("vector",0,true))
        t=@timed prepare(L;vector);spaces[name]=t.value
        gc_time=mode=="boundary" ? @elapsed(GC.gc()) : 0.0
        records[name]=Dict("prepare_seconds"=>t.time,"allocated_bytes"=>t.bytes,"boundary_gc_seconds"=>gc_time,"dimension"=>size(first(t.value.family.terms),1))
        open(io->TOML.print(io,records;sorted=true),joinpath(out,"phases.toml"),"w")
        println((name,seconds=t.time,gc_time));flush(stdout)
    end
    # Keep all four physical operator plans live through the final sample.
    println(sum(size(first(p.family.terms),1) for p in values(spaces)))
end
probe(parse(Int,ARGS[2]),ARGS[3],ARGS[4])
