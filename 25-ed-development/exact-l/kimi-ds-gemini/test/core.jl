using Test, LinearAlgebra, Random, SparseArrays, FuzzySphereCore

@testset "one-dimensional and complete sectors" begin
    s=lowest_states(reshape([2.5],1,1);nev=1)
    @test s.E==[2.5]
    @test s.residuals==[0]
    @test lowest_states(Diagonal([1.,2.,3.]);nev=3).info.complete
end

@testset "complex affine, row ownership and block eigensolver" begin
    rng=MersenneTwister(902)
    X=randn(rng,ComplexF64,75,75)
    Q=Matrix(qr(X).Q)
    energies=vcat(fill(-4.,4),collect(range(-2.,12.;length=71)))
    H=Q*Diagonal(energies)*Q'
    family=AffineFamily((H,Matrix{ComplexF64}(I,75,75)),t->(1.,t))
    op=at(family,0.3)
    x=randn(rng,ComplexF64,75)
    @test apply(op,x)≈(H+0.3I)*x
    s=lowest_states(op;nev=5,method=:iterative,tol=1e-9,maxspace=75)
    @test s.E≈energies[1:5].+0.3 atol=2e-8
    @test norm(s.V[:,1:4]*s.V[:,1:4]' - Q[:,1:4]*Q[:,1:4]')<1e-7
    csr=RowSparseAction(sparse(H);workers=4)
    @test apply(csr,x)≈H*x
    @test apply(csr,randn(rng,ComplexF64,75,3)) isa Matrix{ComplexF64}
    for _ in 1:5
        @test apply(csr,x)≈H*x
    end
end

@testset "window growth and spectrum reuse" begin
    H=Diagonal([0.,1.,1.,1.,2.,3.,4.,5.])
    s=spectral_window(H;cutoff=1.,initial_nev=2)
    @test s.E==[0.,1.,1.,1.]
    @test s.info.guard_states>=2
    c=SpectrumCache(AffineFamily((H,),t->(t,)))
    a=cached_lowest!(c,1.;nev=4)
    @test cached_lowest!(c,1.;nev=2)===a
    @test length(cached_lowest!(c,1.;nev=6).E)==6
    julia_threads=max(1,Base.Threads.nthreads())
    blas_threads=BLAS.get_num_threads()
    map_plan=ExecutionResourcePlan(complete=true,worker_cap=3,
        cpu_budget=julia_threads*blas_threads,julia_threads=julia_threads,
        blas_threads=blas_threads,
        memory_budget_bytes=16*1024^2,baseline_memory_bytes=1024^2,
        safety_margin_bytes=1024^2,task_working_bytes=fill(4096,7),
        task_retained_bytes=fill(sizeof(Int),7),
        task_memory_sources=fill("proven_upper_bound",7))
    @test bounded_map(x->x^2,1:7;workers=3,resource_plan=map_plan)==collect(1:7).^2
    r=bounded_map(x->x==2 ? error("failed physical point") : x,1:3;onerror=:return)
    @test r[1]==1 && r[2] isa ErrorException && r[3]==3
end
