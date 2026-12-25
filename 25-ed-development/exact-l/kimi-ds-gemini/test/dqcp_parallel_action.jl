# Standalone: julia --project=. --threads=4 test/dqcp_parallel_action.jl
using Test, LinearAlgebra, Random, Statistics, SO5DQCP, FuzzySphereCore
BLAS.set_num_threads(1)
# Previous scheduling only: same mathematical contractions, serial layout/orbit work.
function owner_only_mul!(y,A::SO5DQCP.BlockAction,x)
    SO5DQCP.gather!(A,x)
    Threads.@threads :dynamic for gi in eachindex(A.owners)
        SO5DQCP.contract_owner!(A,gi)
    end
    SO5DQCP.scatter_layout!(y,A.sector,A.outputs)
end
function owner_only_mul!(y,A::SO5DQCP.CompactAction,x)
    for oi in eachindex(A.buffers); SO5DQCP.lift_orbit!(A,x,oi); end
    owner_only_mul!(A.output,A.full,A.input)
    for oi in eachindex(A.buffers); SO5DQCP.restrict_orbit!(y,A,oi); end
    y
end
@testset "Reverse transfer transposes are identity-deduplicated concrete matrices" begin
    source=[1.0 2.0 3.0; 4.0 5.0 6.0]
    equal_but_distinct=copy(source)
    cache=IdDict{Matrix{Float64},Matrix{Float64}}()
    transposed=SO5DQCP._reverse_transpose!(cache,source)
    @test transposed isa Matrix{Float64}
    @test transposed == transpose(source)
    @test SO5DQCP._reverse_transpose!(cache,source) === transposed
    @test SO5DQCP._reverse_transpose!(cache,equal_but_distinct) !== transposed
end
@testset "Atomic pair-cache cleanup waits for active shard users" begin
    shard=SO5DQCP._PAIR_CREATE_SHARDS[1]
    shard_lock=SO5DQCP._PAIR_CREATE_LOCKS[1]
    lock(shard_lock)
    shard[(:cleanup_regression,)] = nothing
    started=Channel{Nothing}(1)
    task=Threads.@spawn begin
        put!(started,nothing)
        SO5DQCP.clear_atomic_caches!()
    end
    try
        take!(started)
        yield()
        @test !istaskdone(task)
    finally
        unlock(shard_lock)
    end
    fetch(task)
    @test all(isempty,SO5DQCP._PAIR_CREATE_SHARDS)
end
@testset "DQCP output-owned parallel action" begin
    for N in (4,6)
        s=build_sector(N); U=compact_isometry(s)
        for compact in (false,true)
            serial=hamiltonian(s,-0.915;compact,isometry=U)
            parallel=hamiltonian(s,-0.915;compact,isometry=U,parallel=true)
            clone=action_workspace(parallel)
            rng=MersenneTwister(100+N); x=randn(rng,size(serial,1)); expected=serial*x
            y=similar(expected)
            for _ in 1:5
                mul!(y,parallel,x)
                @test y≈expected atol=2e-11 rtol=2e-12
            end
            @test clone*x≈expected atol=2e-11 rtol=2e-12
            P=compact ? parallel.full : parallel
            Q=compact ? clone.full : clone
            @test P.inputs[1] !== Q.inputs[1]
            for (a,b) in zip(P.owners,Q.owners), (ta,tb) in zip(a,b)
                @test ta.left === tb.left
                @test ta.right === tb.right
                @test ta.scratch !== tb.scratch
            end
            # Force row tiles and parallel orbit loops at small N to exercise paths
            # whose production cost thresholds intentionally skip tiny problems.
            tiles=[SO5DQCP.OwnerTile(gi,r:r) for gi in eachindex(Q.outputs) for r in axes(Q.outputs[gi],1)]
            tiled=SO5DQCP.BlockAction(Q.sector,Q.inputs,Q.outputs,Q.owners,true,tiles,
                                     SO5DQCP.action_bins(ones(length(tiles))),Q.layouts)
            forced=compact ? SO5DQCP.CompactAction(tiled,U) : tiled
            if compact
                forced=SO5DQCP.CompactAction(forced.full,forced.isometry,forced.input,
                    forced.output,forced.buffers,forced.orbit_bins,true)
            end
            for _ in 1:5
                @test forced*x≈expected atol=2e-11 rtol=2e-12
            end
            # Disjoint group gather/scatter also runs concurrently below the size gate.
            full_x=randn(rng,s.dim); roundtrip=similar(full_x)
            Threads.@threads :dynamic for b in eachindex(Q.layouts)
                SO5DQCP.gather_layout!(Q.inputs,s,full_x,Q.layouts[b])
            end
            Threads.@threads :dynamic for b in eachindex(Q.layouts)
                SO5DQCP.scatter_layout!(roundtrip,s,Q.inputs,Q.layouts[b])
            end
            @test roundtrip==full_x
            # Concurrent independent workspaces also exercise shared model matrices.
            other=randn(rng,length(x)); reference=serial*other
            task=Threads.@spawn clone*other
            @test parallel*x≈expected atol=2e-11 rtol=2e-12
            @test fetch(task)≈reference atol=2e-11 rtol=2e-12
            # Disjoint row coverage is the scratch/output race-freedom invariant.
            for gi in eachindex(P.outputs)
                rows=vcat([collect(t.rows) for t in P.tiles if t.group==gi]...)
                @test sort(rows)==collect(axes(P.outputs[gi],1))
            end
            if compact
                serial_spectrum=lowest_states(serial;nev=4,tol=1e-10)
                parallel_spectrum=lowest_states(parallel;nev=4,tol=1e-10)
                @test serial_spectrum.E≈parallel_spectrum.E atol=2e-10
                @test maximum(parallel_spectrum.residuals)<1e-9
            end
            owner_only_mul!(y,clone,x)
            @test y≈expected atol=2e-11 rtol=2e-12
            baseline_times=[@elapsed(for _ in 1:20; owner_only_mul!(y,clone,x); end)/20 for _ in 1:7]
            println((N=N,compact=compact,route="previous owner-only parallel",
                     seconds=median(baseline_times),allocated_bytes=@allocated(owner_only_mul!(y,clone,x))))
            for A in (serial,parallel)
                mul!(y,A,x)
                timings=[@elapsed(for _ in 1:20; mul!(y,A,x); end)/20 for _ in 1:7]
                bytes=@allocated mul!(y,A,x)
                println((N=N,compact=compact,parallel=A===parallel,threads=Threads.nthreads(),
                         seconds=median(timings),allocated_bytes=bytes,
                         groups=length(P.owners),tiles=length(P.tiles)))
            end
        end
    end
end
