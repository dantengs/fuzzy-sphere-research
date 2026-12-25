# Streaming reduced matrix elements vs the materialised route: the block
# contraction must reproduce W_target' * (exact_operator * W_source) to
# floating-point rounding, for the generator candidates and the vector
# insertion, at several (column_block, rhs_block) splits.
using O5Vector, LinearAlgebra, Test

@testset "Streaming reduced matrix elements" begin
    for N in (4, 6)
        ctx = O5Vector.ExactLContext(N)
        scalar = O5Vector.prepare_flavour_hw(N; L=0, M=0, q1=0, q2=0, parity=0,
                                             casimir=0.0, context=ctx)
        desc = O5Vector.prepare_flavour_hw(N; L=1, M=0, q1=0, q2=0, parity=0,
                                           casimir=0.0, context=ctx)
        vec = O5Vector.prepare_flavour_hw(N; L=0, M=0, q1=1, q2=0, parity=1,
                                          casimir=2.0, context=ctx)
        for k in 1:3
            A = O5Vector.generator_candidate(scalar.space, desc.space, k)
            reference = desc.W' * (A * scalar.W)
            for (cb, rb) in ((4096, 64), (97, 5))
                streamed = O5Vector.generator_candidate_reduced(scalar.space, desc.space, k,
                                                               scalar.W, desc.W;
                                                               column_block=cb, rhs_block=rb)
                @test size(streamed) == size(reference)
                @test maximum(abs.(streamed .- reference); init=0.0) < 1e-12
            end
        end
        A = O5Vector.transition(scalar.space, vec.space; channel=:vector, component=1, l=0)
        reference = vec.W' * (A * scalar.W)
        for (cb, rb) in ((4096, 64), (97, 5))
            streamed = O5Vector.transition_reduced(scalar.space, vec.space, scalar.W, vec.W;
                                                   channel=:vector, component=1, l=0,
                                                   column_block=cb, rhs_block=rb)
            @test size(streamed) == size(reference)
            @test maximum(abs.(streamed .- reference); init=0.0) < 1e-12
        end
        # Blocking must not change the answer: different splits agree with each other.
        a = O5Vector.generator_candidate_reduced(scalar.space, desc.space, 1, scalar.W, desc.W;
                                                 column_block=7, rhs_block=3)
        b = O5Vector.generator_candidate_reduced(scalar.space, desc.space, 1, scalar.W, desc.W;
                                                 column_block=4096, rhs_block=64)
        @test maximum(abs.(a .- b); init=0.0) < 1e-14
    end
end
