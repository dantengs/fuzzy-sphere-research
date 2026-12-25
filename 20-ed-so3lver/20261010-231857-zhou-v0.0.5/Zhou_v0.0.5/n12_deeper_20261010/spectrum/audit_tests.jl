using Test,Serialization,SHA
include(joinpath(@__DIR__,"audit_windows.jl"))
root=abspath(ARGS[1]);oldroot=abspath(ARGS[2])
@testset "deeper spectrum metadata rejection gates" begin
    @test_throws ErrorException audit(root,root,40,true)
    @test_throws ErrorException audit(root,joinpath(@__DIR__,"tests","must_not_write"),40,false)
    @test_throws ErrorException audit(oldroot,joinpath(@__DIR__,"tests","must_not_write"),40,true)
    mktempdir(@__DIR__;prefix="negative_") do tmp
        r,_=checked_small(joinpath(root,"run.ckpt"))
        dir=joinpath(tmp,"run.ckpt");mkpath(dir)
        bad=(meta=merge(r.meta,(g=.9437,)),)
        open(io->serialize(io,bad),joinpath(dir,"payload.jls"),"w")
        write(joinpath(dir,"sha256.txt"),hashfile(joinpath(dir,"payload.jls"))*"\n")
        @test_throws ErrorException audit(tmp,joinpath(@__DIR__,"tests","must_not_write"),40,true)
    end
end
