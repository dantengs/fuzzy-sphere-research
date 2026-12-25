using Test, LinearAlgebra, Serialization
include(joinpath(@__DIR__,"..","experiments","n8_pipeline.jl"))
include(joinpath(@__DIR__,"..","experiments","raw_coordinates.jl"))

function raw_coordinate_contractions(model,spaces,states)
    generators=physical_candidates(model,spaces[1],spaces[2])
    vector=vector_insertion(model,spaces[1],spaces[4])
    (;generators=[matrix_elements(O,states[1],states[2]) for O in generators],
        vector=matrix_elements(vector,states[1],states[4]))
end

function raw_coordinate_child(directory)
    for model in ("o5","dqcp")
        fixture=deserialize(joinpath(directory,model*"_fixture.jls"))
        seed=deserialize(joinpath(directory,model*"_basis.jls"))
        spaces=[raw_restore(fixture.config,c,seed) for c in fixture.coordinates]
        # Fail if restoration unexpectedly builds Hamiltonian tasks.
        if model=="dqcp"
            @assert all(p->isempty(p.space.hden_tasks) && isempty(p.space.hpair_base_tasks) &&
                isempty(p.space.transfer_forward_tasks) && isempty(p.space.transition_sector.transitions.density),spaces)
            @assert all(p->p.space.transition_sector.tower===seed,spaces)
        else
            @assert all(p->p.space.context===seed,spaces)
        end
        result=raw_coordinate_contractions(model,spaces,fixture.states)
        serialize(joinpath(directory,model*"_restored.jls"),result)
    end
end

if length(ARGS)>=2 && ARGS[1]=="--restore"
    BLAS.set_num_threads(1)
    raw_coordinate_child(ARGS[2])
else
    @testset "Frozen raw coordinates across processes" begin
        original_blas=BLAS.get_num_threads()
        BLAS.set_num_threads(1)
        try
            mktempdir(;prefix="raw_coordinates_n4_") do directory
                expected=Dict()
                for model in ("o5","dqcp")
                    config=Dict("model"=>model,"N"=>4)
                    seed=raw_basis(config)
                    weights=model=="o5" ? seed.orbit.hw : seed.hw_cache
                    @test sort(collect(keys(weights)))==collect(0:4)
                    # Choose a non-default valid local gauge. A restore that reruns
                    # independent SVDs instead of using basis.jls loses these phases.
                    for (n,multiplets) in weights, (j,U) in multiplets
                        isodd(n+j) && size(U,2)>0 && (U[:,1].*=-1)
                    end
                    serialize(joinpath(directory,model*"_basis.jls"),seed)
                    spaces=[raw_prepare(config,s,seed) for s in ("scalar","descendant","stress","vector")]
                    theta=model=="o5" ? (U1=0.197,h1=-0.0985) : -0.7
                    states=[lowest_states(at(p.family,theta);nev=min(6,size(first(p.family.terms),1)),method=:dense)
                            for p in spaces]
                    coordinates=[raw_coordinates(p,model) for p in spaces]
                    @test all(c->!hasproperty(c,:family) && !hasproperty(c,:context),coordinates)
                    if model=="dqcp"
                        @test all(p->p.space.transition_sector.tower===seed,spaces)
                        @test all(c->!hasproperty(c,:transition_sector),coordinates)
                    else
                        @test all(p->p.space.context===seed,spaces)
                        @test all(c->!hasproperty(c,:terms),coordinates)
                    end
                    expected[model]=raw_coordinate_contractions(model,spaces,states)
                    serialize(joinpath(directory,model*"_fixture.jls"),(;config,coordinates,states))
                end
                # A new Julia process loads the one saved basis gauge and the actual
                # coordinate order; no H construction is used for these contractions.
                project=dirname(@__DIR__)
                run(`$(Base.julia_cmd()) --startup-file=no --compiled-modules=no --project=$project --threads=2 $(@__FILE__) --restore $directory`)
                for model in ("o5","dqcp")
                    result=deserialize(joinpath(directory,model*"_restored.jls"))
                    @test length(result.generators)==length(expected[model].generators)
                    for (a,b) in zip(result.generators,expected[model].generators)
                        @test a ≈ b atol=2e-11 rtol=2e-11
                    end
                    @test result.vector ≈ expected[model].vector atol=2e-11 rtol=2e-11
                    @test norm(result.vector)>1e-6
                    @test any(A->norm(A)>1e-6,result.generators)
                end
            end
        finally
            BLAS.set_num_threads(original_blas)
        end
    end
end
