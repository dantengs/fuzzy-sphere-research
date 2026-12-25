using Test, LinearAlgebra, Random
import SO5DQCP
import FuzzySphereCore

@testset "DQCP optional family terms preserve action and ownership" begin
    rng = MersenneTwister(20260920)
    sector = SO5DQCP.build_sector(4)
    U = SO5DQCP.compact_isometry(sector)
    for compact in (false, true), parallel in (false, true)
        eager = SO5DQCP.affine_family(sector; compact, parallel, isometry=U)
        deferred = SO5DQCP.affine_family(sector; compact, parallel,
                                       isometry=U, materialize_terms=false)
        @test eager.terms isa Tuple
        @test length(eager.terms) == 2
        @test deferred.terms === nothing
        @test deferred.sector === eager.sector === sector
        @test deferred.isometry === eager.isometry
        for theta in (-0.915, 0.0, 0.37)
            A = FuzzySphereCore.at(deferred, theta)
            x = randn(rng, size(A, 1))
            # Independent affine combination exercises both default terms,
            # whereas at() builds one fused contraction traversal.
            expected = eager.terms[1] * x + theta * (eager.terms[2] * x)
            @test A * x ≈ expected atol=2e-11 rtol=2e-11
            @test FuzzySphereCore.at(eager, theta) * x ≈ expected atol=2e-11 rtol=2e-11
        end
    end

    A = SO5DQCP.hamiltonian(sector, -0.915)
    B = FuzzySphereCore.action_workspace(A)
    @test A.sector === B.sector
    @test all(a !== b for (a, b) in zip(A.inputs, B.inputs))
    @test all(a !== b for (a, b) in zip(A.outputs, B.outputs))
    @test !isempty(A.owners) && any(owner -> !isempty(owner), A.owners)
    for (aowner, bowner) in zip(A.owners, B.owners), (a, b) in zip(aowner, bowner)
        @test a.left === b.left
        @test a.right === b.right
        @test a.scratch !== b.scratch
    end

    # Count actual numeric array ownership with one identity set. Shared
    # canonical matrices are excluded; reverse-transpose copies are included.
    shared = IdDict{Any,Nothing}()
    for tasks in (sector.hden_tasks, sector.hpair_base_tasks, sector.transfer_forward_tasks), t in tasks
        shared[t.R13] = nothing
        shared[t.R24] = nothing
    end
    owned = IdDict{Any,Nothing}()
    for x in (A.inputs..., A.outputs...)
        owned[x] = nothing
    end
    for owner in A.owners, t in owner
        owned[t.scratch] = nothing
        haskey(shared, t.left) || (owned[t.left] = nothing)
        haskey(shared, t.right) || (owned[t.right] = nothing)
    end
    actual_owned_payload = sum(sizeof(x) for x in keys(owned); init=0)
    estimate = SO5DQCP._exact_l_hamiltonian_action_bytes(sector.groups, sector.dim, sector.N)
    @test estimate >= actual_owned_payload > 0
    @test !isempty(shared)

    # An executor without contractions owns just its input/output planes:
    # no canonical payload may be charged via an action-wide surcharge.
    @test SO5DQCP._exact_l_hamiltonian_action_bytes([], 17, 4) == 2 * 17 * sizeof(Float64)

    model = SO5DQCP.exact_l_context_memory_model(4, 0, 0, 0; max_states=14, threads=1)
    @test model.complete
    @test sum(last.(model.components); init=0) == model.peak_bytes
    @test maximum(values(model.phase_components)) == model.peak_bytes
end
