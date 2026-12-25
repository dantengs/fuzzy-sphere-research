using LinearAlgebra, Random, Test, FuzzySphereCore, SO5DQCP
BLAS.set_num_threads(1)
root=normpath(joinpath(@__DIR__,"..","..","kimi-ds-gemini"))
module DQCPObservableTests
include(joinpath(@__DIR__,"..","..","kimi-ds-gemini","test","dqcp_observables.jl"))
end
println("Julia=",VERSION," threads=",Threads.nthreads()," BLAS=",BLAS.get_num_threads())
for name in ("test_w07_density_tensor_plan_contract.jl", "test_memory_concurrency.jl", "test_exact_l_memory_admission.jl")
    println("\nINCLUDE ",name); flush(stdout)
    include(joinpath(root,"test",name))
end
@testset "Independent streamed C action and arena lifecycle" begin
    MG=FuzzySphereCore.MemoryGovernance
    for ell in (0,1)
        s=SO5DQCP.build_sector(3;two_L=2ell)
        c=SO5DQCP.so5_casimir(s;parallel=false)
        x=randn(MersenneTwister(2026+ell),ComplexF64,s.dim)
        MG.clear_workspace_caches!()
        expected=c*x
        before=MG.workspace_cache_size()
        got=zeros(ComplexF64,s.dim)
        SO5DQCP.apply_so5_casimir_streamed!(got,s,x;parallel=false)
        after=MG.workspace_cache_size()
        println("L=",ell," dim=",s.dim," streamed_vs_plan=",norm(got-expected)," fallback_before=",before," fallback_after=",after)
        @test norm(got-expected)<1e-10
        @test after==before
        try
            MG.with_workspace_arena() do
                c*x
                error("deliberate arena unwind")
            end
        catch err
            @test occursin("deliberate arena unwind",sprint(showerror,err))
        end
        @test MG.workspace_cache_size()==before
        MG.clear_workspace_caches!()
        @test MG.workspace_cache_size()==0
    end
end

