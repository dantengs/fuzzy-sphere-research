using SO5DQCP, FuzzySphereCore, LinearAlgebra, TOML
BLAS.set_num_threads(1)
function bufferbytes(acts)
    seen=IdDict{Any,Nothing}()
    add(a)=(seen[a]=nothing)
    function visit(A)
        if A isa SO5DQCP.ObservableSum
            if A.ws !== nothing;add(A.ws.bx);add(A.ws.by);end
            for (_,B) in A.terms;visit(B);end
        elseif A isa SO5DQCP.DensityTensor
            foreach(add,A.inputs);foreach(add,A.outputs)
            for owner in A.owners,t in owner;add(t.scratch);end
        elseif A isa SO5DQCP.SO5Casimir
            for (f,b) in A.terms;visit(f);visit(b);end
        end
    end
    foreach(visit,acts)
    sum(sizeof(a) for a in keys(seen);init=0)
end
s=SO5DQCP.build_sector(3;two_L=0)
O=SO5DQCP.flavour_charge(s,s,Matrix{ComplexF64}(I,4,4))
println("PLAN wrapper_ws_nothing=",O.ws===nothing," underlying_mutable_buffer_bytes=",bufferbytes([O]))
tls=task_local_storage();dict=get!(()->Dict{UInt,Any}(),tls,:__FS_workspaces__);empty!(dict)
x=ones(s.dim);y=zeros(s.dim)
rows=Dict{String,Any}[]
for step in 1:4
    SO5DQCP.apply_so5_casimir_streamed!(y,s,x;parallel=false)
    GC.gc(true)
    row=Dict("step"=>step,"tls_cached_actions"=>length(dict),"retained_numeric_buffers_bytes"=>bufferbytes(values(dict)),"output_norm"=>norm(y))
    push!(rows,row);println("RETENTION ",row);flush(stdout)
end
open(io->TOML.print(io,Dict("N"=>3,"rows"=>rows)),joinpath(@__DIR__,"memory_retention_results.toml"),"w")
empty!(dict)
