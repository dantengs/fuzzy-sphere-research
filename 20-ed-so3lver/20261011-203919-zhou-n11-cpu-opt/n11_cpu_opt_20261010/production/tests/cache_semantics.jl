using Test, TOML, Serialization
module Candidate
include(joinpath(@__DIR__,"../code/pair_runner.jl"))
end
length(ARGS)==3||error("cache_semantics.jl N SOURCE NEW_OUTPUT")
N=parse(Int,ARGS[1]);N in (4,6)||error("Small fixture only")
source=abspath(ARGS[2]);output=abspath(ARGS[3]);ispath(output)&&error("Use fresh output")
mkpath(output)
m=Candidate.checked_checkpoint_cached(joinpath(source,"run.ckpt");small=true).meta
p=Dict{String,Any}("N"=>N,"g"=>m.g,"source_root"=>source,"output_root"=>joinpath(output,"run"),
    "source_run_sha256"=>Candidate.hashfile(joinpath(source,"run.ckpt/payload.jls")),
    "basis_sha256"=>Candidate.hashfile(joinpath(source,"segment_spaces.ckpt/payload.jls")),
    "initial_nev"=>8,"maximum_nev"=>160,"build_native"=>2,"build_blas"=>2,
    "action_threads"=>2,"action_blas"=>1,"projection_blas"=>2,"orthog_blas"=>2,"context_cache_gib"=>1.)
profile=joinpath(output,"profile.toml");Candidate.write_toml(profile,p)
@testset "metadata reads authenticate without deserializing vectors" begin
    before=copy(Candidate.IO_COUNTS)
    w=Candidate.frozen_window(p,0,0,0;vectors=false)
    @test w.V===nothing
    @test Candidate.IO_COUNTS["payload_deserializations"]==before["payload_deserializations"]
    counts=copy(Candidate.IO_COUNTS)
    repeated=Candidate.frozen_window(p,0,0,0;vectors=false)
    @test repeated===w
    @test Candidate.IO_COUNTS==counts
end
ctx=Candidate.PairContext(p,0,0;profile_path=profile)
@testset "bounded same-pair vector cache and source authentication" begin
    w=Candidate.frozen_window(p,0,0,0;context=ctx)
    counts=copy(Candidate.IO_COUNTS)
    repeated=Candidate.frozen_window(p,0,0,0;context=ctx)
    @test repeated===w
    @test Candidate.IO_COUNTS==counts
    @test ctx.cache_bytes<=ctx.max_cache_bytes
    @test_throws ErrorException Candidate.frozen_window(p,0,1,0;context=ctx)
    mutated=copy(p);mutated["g"]+=.001
    @test_throws ErrorException Candidate.context_assert(ctx,mutated,0,0)
end
@testset "same-size payload mutation invalidates stat digest cache" begin
    ck=joinpath(output,"mutation.ckpt");Candidate.save_checkpoint(ck,(value=1234,))
    @test Candidate.checked_checkpoint_cached(ck;small=true).value==1234
    file=joinpath(ck,"payload.jls");bytes=read(file);bytes[end]=xor(bytes[end],0x01);write(file,bytes)
    @test_throws ErrorException Candidate.checked_checkpoint_cached(ck;small=true)
end
@testset "metadata-only source index rejects shape and energy tampering" begin
    # Only own files are changed; payload/data files are readonly copies/links.
    badroot=joinpath(output,"bad_source")
    for rel in ("run.ckpt",joinpath("blocks","s0_s0_L0","eig.ckpt"),joinpath("blocks","s0_s0_L0","result_h.ckpt"))
        src=joinpath(source,rel);dst=joinpath(badroot,rel);mkpath(dst)
        for name in readdir(src)
            isfile(joinpath(src,name))||continue
            cp(joinpath(src,name),joinpath(dst,name))
        end
    end
    badp=copy(p);badp["source_root"]=badroot
    ip=joinpath(badroot,"blocks/s0_s0_L0/eig.ckpt/index.jls")
    index=open(deserialize,ip)
    wrong=merge(index,(vector_shape=(index.dim+1,length(index.energy)),))
    open(io->serialize(io,wrong),ip,"w")
    write(joinpath(dirname(ip),"index.sha256.txt"),Candidate.hashfile(ip)*"\n")
    @test_throws ErrorException Candidate.frozen_window(badp,0,0,0;vectors=false)
    wrong=merge(index,(energy=copy(index.energy),));wrong.energy[1]+=1.0
    open(io->serialize(io,wrong),ip,"w")
    write(joinpath(dirname(ip),"index.sha256.txt"),Candidate.hashfile(ip)*"\n")
    @test_throws ErrorException Candidate.frozen_window(badp,0,0,0;vectors=false)
end
Candidate.context_release!(ctx)
@test isempty(ctx.cache)&&isempty(ctx.persistent)&&ctx.sp===nothing&&ctx.cache_bytes==0
Candidate.run_pair(profile,0,0)
@testset "indexed target metadata and execution-only identity changes" begin
    path=joinpath(p["output_root"],"targets/s0_s0_L3.ckpt")
    counts=copy(Candidate.IO_COUNTS);meta=Candidate.checked_checkpoint_metadata(path)
    @test Candidate.IO_COUNTS["payload_deserializations"]==counts["payload_deserializations"]
    @test !hasproperty(meta,:V)
    policy2=copy(p);policy2["orthog_blas"]=1
    @test Candidate.semantic_digest(policy2)==Candidate.semantic_digest(p)
    @test Candidate.execution_policy(policy2)!=Candidate.execution_policy(p)
    @test Candidate.verify_target_identity(path,meta,policy2,profile)
    wrong=copy(p);wrong["g"]+=.001
    @test Candidate.semantic_digest(wrong)!=Candidate.semantic_digest(p)
end
Candidate.write_toml(joinpath(output,"acceptance.toml"),Dict("status"=>"passed","N"=>N,"code_sha"=>Candidate.code_sha(),"test_sha"=>Candidate.hashfile(@__FILE__),"semantic_sha"=>Candidate.semantic_digest(p),"io_counts"=>copy(Candidate.IO_COUNTS)))
println("CANDIDATE_CACHE_SEMANTICS_PASS N=",N)
