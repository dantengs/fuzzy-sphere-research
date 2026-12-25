using Test, LinearAlgebra, SHA

# Source-only inclusion: FuzzifiED names occur inside function bodies and are
# not evaluated here.  This catches include/world-scope problems while the
# full numerical integration remains a mandatory cluster-example cache pilot.
sha(path)=bytes2hex(SHA.sha256(read(path)))
payload_labels(payload)=Int.(getproperty(payload,:sector))
include(joinpath(@__DIR__,"n6_n9_action_factory.jl"))

@testset "N6--N9 factory conventions" begin
    matrices=n6n9_tensor_matrices()
    @test isfinite(matrices.fgf_trace)
    @test isfinite(matrices.ggg_trace)
    @test abs(matrices.fgf_trace)>0
    @test abs(matrices.ggg_trace)>0
    @test isfile(N6N9_FACTORY_SOURCE)
    @test n6n9_sum_observables !== nothing
end
