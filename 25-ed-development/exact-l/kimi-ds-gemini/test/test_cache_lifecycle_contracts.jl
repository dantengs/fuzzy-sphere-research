using Test, SparseArrays, Serialization

include(joinpath(@__DIR__, "..", "scripts", "load.jl"))
include(joinpath(@__DIR__, "..", "experiments", "n8_pipeline.jl"))

function cache_fixture_metadata()
    identity=_o5_operator_cache_identity()
    _o5_operator_cache_metadata(;N=8,L=0,M=0,q1=0,q2=0,parity=0,U1=1.0,h1=0.25,
        sector_id="fixture_o5_scalar",identity)
end

function cache_fixture_payload()
    H_terms=ntuple(i->spdiagm(0=>Float64[i,i+1]),3)
    C2=spdiagm(0=>[0.0,2.0])
    (;H_terms,C2)
end

@testset "W05 O5 operator cache identity and payload integrity" begin
    metadata=cache_fixture_metadata()
    payload=cache_fixture_payload()
    identity=_o5_operator_cache_identity()
    @test length(identity.basis_operator_source_fingerprint)==64
    @test length(identity.project_sha256)==64
    @test length(identity.manifest_sha256)==64
    @test length(identity.o5_project_sha256)==64
    @test length(identity.core_project_sha256)==64
    @test metadata.julia_version==string(VERSION)
    @test metadata.basis_operator_source_fingerprint==identity.basis_operator_source_fingerprint

    mktempdir() do directory
        path=joinpath(directory,"fixture.jls")
        _write_o5_operator_cache(path,metadata,payload.H_terms,payload.C2)
        @test isfile(path)
        @test isempty(filter(name->occursin(".tmp.",name),readdir(directory)))

        loaded=_load_o5_operator_cache(path,metadata)
        @test loaded.payload !== nothing
        @test !loaded.can_write
        @test loaded.payload.H_terms==payload.H_terms
        @test loaded.payload.C2==payload.C2

        raced_payload=(;H_terms=payload.H_terms,C2=spdiagm(0=>[3.0,4.0]))
        second_write=_write_o5_operator_cache(path,metadata,raced_payload.H_terms,raced_payload.C2)
        @test !second_write.committed
        @test _load_o5_operator_cache(path,metadata).payload.C2==payload.C2

        changed_identities=(
            merge(metadata,(;N=metadata.N+1)),
            merge(metadata,(;L=metadata.L+1)),
            merge(metadata,(;M=metadata.M+1)),
            merge(metadata,(;q1=metadata.q1+1)),
            merge(metadata,(;q2=metadata.q2+1)),
            merge(metadata,(;parity=metadata.parity+1)),
            merge(metadata,(;U1=metadata.U1+0.25)),
            merge(metadata,(;h1=metadata.h1+0.25)),
            merge(metadata,(;sector_id="different-sector")),
            merge(metadata,(;schema_version=metadata.schema_version+1)),
            merge(metadata,(;operator_cache_schema_version=metadata.operator_cache_schema_version+1)),
            merge(metadata,(;julia_version="different-julia")),
            merge(metadata,(;project_sha256="different-project")),
            merge(metadata,(;manifest_sha256="different-manifest")),
            merge(metadata,(;o5_project_sha256="different-o5-project")),
            merge(metadata,(;core_project_sha256="different-core-project")),
            merge(metadata,(;basis_operator_source_fingerprint="different-source")))
        for (i,changed) in enumerate(changed_identities)
            stale_path=joinpath(directory,"stale_$i.jls")
            _write_o5_operator_cache(stale_path,metadata,payload.H_terms,payload.C2)
            rejected=_load_o5_operator_cache(stale_path,changed)
            @test rejected.payload === nothing
            @test rejected.can_write
            @test !isfile(stale_path)
            @test count(name->startswith(name,basename(stale_path)*".invalid."),readdir(directory))==1
        end

        # The rejected entry becomes a cache miss, while its original bytes remain diagnosable.
        record=_o5_operator_cache_record(metadata,payload.H_terms,payload.C2)
        damaged_bytes=copy(record.payload_bytes)
        damaged_bytes[1]=xor(damaged_bytes[1],0x01)
        damaged_record=merge(record,(;payload_bytes=damaged_bytes))
        open(path,"w") do io
            serialize(io,damaged_record)
        end
        rejected_hash=_load_o5_operator_cache(path,metadata)
        @test rejected_hash.payload === nothing
        @test rejected_hash.can_write
        @test !isfile(path)
        @test count(name->startswith(name,"fixture.jls.invalid."),readdir(directory))==1

        # A schema-less legacy tuple is never reused; it is quarantined for diagnosis.
        legacy_path=joinpath(directory,"legacy.jls")
        open(legacy_path,"w") do io
            serialize(io,(;metadata,H_terms=payload.H_terms,C2=payload.C2))
        end
        rejected_legacy=_load_o5_operator_cache(legacy_path,metadata)
        @test rejected_legacy.payload === nothing
        @test rejected_legacy.can_write
        @test !isfile(legacy_path)
        @test count(name->startswith(name,"legacy.jls.invalid."),readdir(directory))==1

        # The caller can atomically rebuild the miss without deleting its archived source.
        _write_o5_operator_cache(legacy_path,metadata,payload.H_terms,payload.C2)
        rebuilt=_load_o5_operator_cache(legacy_path,metadata)
        @test rebuilt.payload !== nothing
        @test !rebuilt.can_write
        @test count(name->startswith(name,"legacy.jls.invalid."),readdir(directory))==1
    end
end

@testset "W06 Casimir projection cleanup ownership" begin
    cleanup_calls=String[]
    cleanup_fn=function (stage;verbose=false)
        @test verbose===false
        push!(cleanup_calls,stage)
        0.0
    end

    standalone_result=SO5DQCP._with_casimir_projection_cleanup(
        :standalone,"fixture standalone",cleanup_fn) do
        :complete
    end
    @test standalone_result==:complete
    @test cleanup_calls==["fixture standalone"]

    empty!(cleanup_calls)
    deferred_result=SO5DQCP._with_casimir_projection_cleanup(
        :deferred,"fixture deferred",cleanup_fn) do
        :complete
    end
    @test deferred_result==:complete
    @test isempty(cleanup_calls)

    @test_throws ErrorException begin
        SO5DQCP._with_casimir_projection_cleanup(
            :standalone,"fixture standalone error",cleanup_fn) do
            error("synthetic projection failure")
        end
    end
    @test cleanup_calls==["fixture standalone error"]

    empty!(cleanup_calls)
    arena_ref=Ref{Any}(nothing)
    @test_throws ErrorException begin
        FuzzySphereCore.MemoryGovernance.with_workspace_arena() do arena
            arena_ref[]=arena
            arena.entries[:fixture]=:owned_by_solve
            SO5DQCP._with_casimir_projection_cleanup(
                :deferred,"fixture solve error",cleanup_fn) do
                error("synthetic deferred projection failure")
            end
        end
    end
    @test isempty(arena_ref[].entries)
    @test isempty(cleanup_calls)
end
