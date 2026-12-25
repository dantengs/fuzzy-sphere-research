function source_digest()
    io=IOBuffer()
    for file in sort(filter(f->endswith(f,".jl"),readdir(@__DIR__)))
        write(io,file,'\0',replace(read(joinpath(@__DIR__,file),String),"\r\n"=>"\n"),'\0')
    end
    bytes2hex(sha256(take!(io)))
end

"""Write rank-only artifacts, compiling and releasing one shard at a time.

Preparation still requires the supplied full operator on ONE preparation host.
Solve processes load only their shard in a fresh process, not the original Tcc
library or segment bases. Serialization is Julia-version-dependent and intended
only for trusted files built with the same code/runtime on every rank.
"""
function write_shards(directory::AbstractString, op, partition::OwnerPartition;
                      budgets, krylov_vectors::Int, workers::Int=Threads.nthreads(),
                      provenance::AbstractDict=Dict{String,Any}())
    ispath(directory) && throw(ArgumentError("destination already exists; choose a new shard directory"))
    length(budgets)==length(partition) || throw(DimensionMismatch("rank budgets"))
    # All ranks must fit before producing any output.
    reports = [compile_rank(op,partition,r;workers,krylov_vectors,
                           memory_budget_bytes=budgets[r],dry_run=true) for r in 1:length(partition)]
    mkpath(directory)
    records = Dict{String,Any}[]
    for r in 1:length(partition)
        shard = compile_rank(op,partition,r;workers,krylov_vectors,memory_budget_bytes=budgets[r])
        filename = "rank_$(lpad(r-1,4,'0')).jls"
        path = joinpath(directory,filename)
        open(path,"w") do io
            serialize(io,(format="xnode-0.0.2",julia_version=string(VERSION),
                          partition=partition,operator=shard,rank=r))
        end
        digest = open(sha256,path)
        push!(records,Dict("rank"=>r-1,"file"=>filename,"sha256"=>bytes2hex(digest),
                          "file_bytes"=>filesize(path),"local_length"=>local_length(shard.layout),
                          "payload_bytes"=>reports[r].total_bytes))
        shard = nothing
        GC.gc(true)
    end
    manifest = Dict{String,Any}("format"=>"xnode-0.0.2","julia_version"=>string(VERSION),
        "xnode_source_sha256"=>source_digest(),
        "ranks"=>length(partition),"mode"=>string(partition.mode),"symmetry_reduced"=>false,
        "global_length"=>partition.layouts[1].global_length,"vector_slots"=>krylov_vectors,
        "workers"=>workers,"shards"=>records,"provenance"=>Dict(provenance))
    # Manifest is the completion marker; a partial directory must not be used.
    open(joinpath(directory,"manifest.toml"),"w") do io
        TOML.print(io,manifest;sorted=true)
    end
    manifest
end

function read_shard(directory::AbstractString, rank::Int; verify::Bool=true,
                    max_file_bytes::Integer=typemax(Int))
    manifest = TOML.parsefile(joinpath(directory,"manifest.toml"))
    manifest["format"]=="xnode-0.0.2" || error("unsupported shard format")
    manifest["xnode_source_sha256"]==source_digest() || error("xnode source differs from shard producer")
    manifest["julia_version"]==string(VERSION) || error("Julia version differs from preparation host")
    1 <= rank <= manifest["ranks"] || throw(ArgumentError("rank out of range"))
    entry = manifest["shards"][rank]
    entry["rank"] == rank-1 || error("manifest rank order mismatch")
    filename = entry["file"]
    basename(filename)==filename || error("shard filename must be a basename")
    path = joinpath(directory,filename)
    filesize(path)==entry["file_bytes"] || error("shard length mismatch")
    filesize(path)<=max_file_bytes || error("shard file exceeds memory load allowance")
    verify && bytes2hex(open(sha256,path)) != entry["sha256"] && error("shard SHA-256 mismatch")
    payload = deserialize(path)
    payload.format==manifest["format"] && payload.rank==rank || error("shard identity mismatch")
    payload.operator.layout.rank == rank || error("operator rank mismatch")
    (operator=payload.operator,partition=payload.partition,manifest=manifest)
end
