using Test, LinearAlgebra, Random, Serialization, SparseArrays
include(joinpath(@__DIR__, "..", "experiments", "n8_pipeline.jl"))

# Standalone: julia --project=. --threads=2 test/o5_operator_checkpoint.jl
# All four physical sectors are assembled afresh, then loaded into a new shared
# context. Tensor reconstruction checks the basis phases used by the saved H/C2.
let original_blas_threads=BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        mktempdir(;prefix="o5_operator_checkpoint_n4_") do cache
            fresh,theta=model_preparation("o5",4;parallel=false,operator_cache=cache)
            sectors=((0,false),(1,false),(2,false),(0,true))
            a=[fresh(L;vector=v) for (L,v) in sectors]
            reload,_=model_preparation("o5",4;parallel=true,operator_cache=cache)
            b=[reload(L;vector=v) for (L,v) in sectors]

            @testset "O5 N4 native operator checkpoint" begin
                @test a[1].context !== b[1].context
                @test all(p->p.context===b[1].context,b)
                @test length(readdir(cache))==4
                for (p,q) in zip(a,b)
                    n=length(p.space)
                    @test p.space.states==q.space.states
                    X=randn(MersenneTwister(n),ComplexF64,n,3)
                    for k in 1:3
                        @test apply(p.family.terms[k],X) ≈ apply(q.family.terms[k],X) atol=2e-13 rtol=2e-13
                        @test Threads.nthreads()>1 ? q.family.terms[k] isa RowSparseAction :
                            q.family.terms[k] isa SparseMatrixCSC
                    end
                    @test apply(p.observables.C2,X) ≈ apply(q.observables.C2,X) atol=2e-13 rtol=2e-13
                    @test p.observables.L2==q.observables.L2
                    Hp=at(p.family,theta); Hq=at(q.family,theta)
                    @test apply(Hp,X) ≈ apply(Hq,X) atol=2e-13 rtol=2e-13
                    ep=lowest_states(Hp;nev=min(n,6),method=:dense)
                    eq=lowest_states(Hq;nev=min(n,6),method=:dense)
                    @test ep.E ≈ eq.E atol=2e-13 rtol=2e-13
                end
                for name in readdir(cache;join=true)
                    stored=deserialize(name)
                    @test propertynames(stored)==(:metadata,:H_terms,:C2)
                    @test all(A->A isa SparseMatrixCSC,stored.H_terms)
                    @test stored.C2 isa SparseMatrixCSC
                end
                Va=vector_insertion("o5",a[1],a[4])
                Vb=vector_insertion("o5",b[1],b[4])
                @test Va ≈ Vb atol=2e-13 rtol=2e-13
                Ga=physical_candidates("o5",a[1],a[2])
                Gb=physical_candidates("o5",b[1],b[2])
                @test all(isapprox(x,y;atol=2e-13,rtol=2e-13) for (x,y) in zip(Ga,Gb))
                wrong,_=model_preparation("o5",6;parallel=false,operator_cache=cache)
                @test_throws ErrorException wrong(0)
            end
        end
    finally
        BLAS.set_num_threads(original_blas_threads)
    end
end
