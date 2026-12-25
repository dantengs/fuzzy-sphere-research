using Test, LinearAlgebra, Random, SparseArrays, FuzzySphereCore
BLAS.set_num_threads(1)

# Independent review oracles: the solver sees mul! and size only.
struct ReviewAction{T,M} <: AbstractMatrix{T}
    matrix::M
end
ReviewAction(M)=ReviewAction{eltype(M),typeof(M)}(M)
Base.size(H::ReviewAction)=size(H.matrix)
Base.size(H::ReviewAction,d::Int)=size(H.matrix,d)
LinearAlgebra.mul!(y::AbstractVector,H::ReviewAction,x::AbstractVector)=mul!(y,H.matrix,x)

# Explicit W10 selected-target-row protocol for this test wrapper. The row-tile
# method exposes a view of the wrapped dense matrix, so contraction calls only
# `mul!` on the selected rows and never builds the full action output. A custom
# matrix-free wrapper that only implements vector `mul!` must remain unsupported.
FuzzySphereCore._matrix_elements_has_row_tiles(::ReviewAction)=true
FuzzySphereCore._matrix_elements_tile_block(H::ReviewAction,rows)=view(H.matrix,rows,:)

@testset "independent restarted matrix-free spectra" begin
    rng=MersenneTwister(735119)
    n=310
    U=Matrix(qr(randn(rng,ComplexF64,n,n)).Q)
    exact=vcat(fill(-3.,3),-1.,collect(range(0.,15.;length=n-4)))
    M=U*Diagonal(exact)*U'
    s=lowest_states(ReviewAction(M);nev=5,method=:iterative,maxspace=48,
        blocksize=7,maxiter=1000,tol=1e-10)
    @test maximum(abs.(s.E-exact[1:5]))<1e-8
    @test norm(s.V[:,1:3]*s.V[:,1:3]'-U[:,1:3]*U[:,1:3]')<1e-8
    @test norm(M*s.V-s.V*Diagonal(s.E))<1e-8
    @test norm(s.V'*s.V-I)<1e-10
    @test s.info.matvecs>48 # necessarily traversed restart boundary
    println("INDEPENDENT dense-action n=$n restarted: iterations=$(s.info.iterations), matvecs=$(s.info.matvecs), energy_error=$(maximum(abs.(s.E-exact[1:5]))), absolute_residual=$(maximum(s.info.absolute_residuals))")

    n=333
    B=sprandn(rng,ComplexF64,n,n,0.025)
    M=B+B'+spdiagm(0=>collect(range(-8.,18.;length=n)))
    oracle=eigen(Hermitian(Matrix(M)))
    H=RowSparseAction(M;workers=4)
    s=lowest_states(H;nev=5,method=:iterative,maxspace=48,blocksize=7,maxiter=1000,tol=1e-10)
    @test maximum(abs.(s.E-oracle.values[1:5]))<1e-8
    @test norm(M*s.V-s.V*Diagonal(s.E))<1e-8
    println("INDEPENDENT sparse n=$n restarted: iterations=$(s.info.iterations), matvecs=$(s.info.matvecs), energy_error=$(maximum(abs.(s.E-oracle.values[1:5]))), absolute_residual=$(maximum(s.info.absolute_residuals))")
end

@testset "independent rectangular phases and K2 projected energies" begin
    rng=MersenneTwister(6331)
    Qs=Matrix(qr(randn(rng,ComplexF64,14,5)).Q)[:,1:5]
    Qt=Matrix(qr(randn(rng,ComplexF64,11,4)).Q)[:,1:4]
    O=randn(rng,ComplexF64,11,14)
    source=StateSet(1.:5.,Qs,zeros(5)); target=StateSet(1.:4.,Qt,zeros(4))
    Cs=Diagonal(exp.(im*randn(rng,5))); Ct=Diagonal(exp.(im*randn(rng,4)))
    phased_source=StateSet(source.E,Qs*Cs,zeros(5)); phased_target=StateSet(target.E,Qt*Ct,zeros(4))
    @test matrix_elements(ReviewAction(O),phased_source,phased_target)≈Ct'*(Qt'*O*Qs)*Cs
    U=Matrix(qr(randn(rng,ComplexF64,8,8)).Q)
    K2=U*Diagonal([0.,0.01,0.02,2.,3.,4.,5.,6.])*U'
    A=randn(rng,ComplexF64,8,8); H=A+A'
    result=project_small_k(ReviewAction(H),K2;threshold=0.1)
    oracle=eigen(Hermitian(U[:,1:3]'*H*U[:,1:3]))
    @test result.states.E≈oracle.values
    @test norm(result.states.V'*H*result.states.V-Diagonal(result.states.E))<1e-10
    @test result.states.info.absolute_residuals≈[norm(H*v-e*v) for (e,v) in zip(result.states.E,eachcol(result.states.V))]
end

@testset "independent spectral window clusters and guards" begin
    H=ReviewAction(Diagonal(vcat(-2.,fill(0.,6),collect(1.:293.))))
    s=spectral_window(H;cutoff=0.01,initial_nev=3,guard=2,maxstates=32,
        method=:iterative,maxspace=100,maxiter=1000,tol=1e-10)
    @test length(s.E)==7
    @test maximum(abs.(s.E-vcat(-2.,zeros(6))))<1e-8
    @test s.info.guard_states>=2
    @test s.info.multiplicity_evidence==:block_residual_only
    @test_throws ErrorException spectral_window(Diagonal(collect(1.:10.));cutoff=5.,initial_nev=2,maxstates=5)
    println("INDEPENDENT spectral window: kept=$(length(s.E)), solved=$(s.info.solved_states), guards=$(s.info.guard_states)")
end

# These probes preserve evidence without assuming an author-selected acceptance threshold.
let
    family=AffineFamily((Diagonal([1.,2.,3.]),),t->(t,))
    x=ComplexF64[1+im,2-im,-im]
    y=apply(at(family,2.),x)
    @test y≈2Diagonal([1.,2.,3.])*x
    @test at(family,2.)*x≈y
    println("INDEPENDENT real-affine complex-input error=",norm(y-2Diagonal([1.,2.,3.])*x))
    n=310; offset=1e12
    raw=collect(range(-5.,25.;length=n)); H=ReviewAction(Diagonal(raw.+offset))
    s=lowest_states(H;nev=4,method=:iterative,tol=1e-9,maxspace=48)
    println("INDEPENDENT energy-offset probe: iterations=$(s.info.iterations), energy_error=$(maximum(abs.(s.E-(raw[1:4].+offset)))), absolute_residual=$(maximum(s.info.absolute_residuals)), normalized_residual=$(maximum(s.residuals))")
    seed=Matrix{Float64}(I,n,n)[:,2:5]
    seeded=lowest_states(ReviewAction(Diagonal(raw));nev=4,method=:iterative,tol=1e-10,seed)
    @test maximum(abs.(seeded.E-raw[1:4]))<1e-8
    println("INDEPENDENT exact-excited seed probe: iterations=$(seeded.info.iterations), energies=$(seeded.E), true_lowest=$(raw[1:4]), absolute_residual=$(maximum(seeded.info.absolute_residuals))")
    many=lowest_states(ReviewAction(Diagonal(raw));nev=4,method=:iterative,tol=1e-10,
        maxspace=48,seed=Matrix{Float64}(I,n,n)[:,2:150],maxiter=1000)
    @test maximum(abs.(many.E-raw[1:4]))<1e-8
    phased=lowest_states(ReviewAction(Diagonal(raw));nev=4,method=:iterative,tol=1e-10,
        seed=im*seed,maxiter=1000)
    @test maximum(abs.(phased.E-raw[1:4]))<1e-8
    shifted=lowest_states(ReviewAction(Diagonal(raw.+1e6));nev=4,method=:iterative,
        tol=1e-9,atol=1e-6,maxspace=48,maxiter=1000)
    @test maximum(shifted.info.absolute_residuals)<=1e-6
    @test maximum(abs.(shifted.E-(raw[1:4].+1e6)))<1e-6
    println("INDEPENDENT many-excited seeds: iterations=$(many.info.iterations), error=$(maximum(abs.(many.E-raw[1:4]))); complex-phase seeds error=$(maximum(abs.(phased.E-raw[1:4])))")
    println("INDEPENDENT offset=1e6 with atol=1e-6: iterations=$(shifted.info.iterations), error=$(maximum(abs.(shifted.E-(raw[1:4].+1e6)))), absolute_residual=$(maximum(shifted.info.absolute_residuals))")
end

@testset "independent task-owned affine actions" begin
    rng=MersenneTwister(451)
    A=randn(rng,ComplexF64,64,64); A=A+A'
    B=randn(rng,ComplexF64,64,64); B=B+B'
    family=AffineFamily((ReviewAction(A),ReviewAction(B)),t->(1.,t))
    X=[randn(rng,ComplexF64,64,3) for _ in 1:20]
    job_list=collect(enumerate(X))
    # The test's 64x64 actions have small, bounded task-local scratch; captured
    # operators and inputs are covered by the shared baseline reservation.
    map_plan=ExecutionResourcePlan(complete=true,worker_cap=4,
        cpu_budget=max(1,Base.Threads.nthreads()),julia_threads=max(1,Base.Threads.nthreads()),
        blas_threads=BLAS.get_num_threads(),memory_budget_bytes=128*1024^2,
        baseline_memory_bytes=16*1024^2,safety_margin_bytes=16*1024^2,
        task_working_bytes=fill(8*1024^2,length(X)),
        task_retained_bytes=fill(sizeof(Float64),length(X)),
        task_memory_sources=fill("proven_upper_bound",length(X)))
    result=bounded_map(job_list;workers=4,resource_plan=map_plan) do pair
        i,x=pair
        H=at(family,i/10)
        y=apply(H,x)
        for _ in 1:10
            y=apply(H,x)
            yield()
        end
        norm(y-(A+i/10*B)*x)
    end
    @test maximum(result)<1e-10
    println("INDEPENDENT concurrent affine maximum error=",maximum(result))
    nested=AffineFamily((at(family,0.2),),t->(t,))
    H1=at(nested,1.); H2=at(nested,2.)
    @test H1.terms[1].scratch!==H2.terms[1].scratch
    @test H1.terms[1].scratch!==nested.terms[1].scratch
    result=bounded_map(job_list;workers=4,resource_plan=map_plan) do pair
        i,x=pair
        H=at(nested,i/10)
        y=apply(H,x)
        for _ in 1:10
            y=apply(H,x)
            yield()
        end
        norm(y-i/10*(A+0.2B)*x)
    end
    @test maximum(result)<1e-10
    println("INDEPENDENT nested concurrent affine maximum error=",maximum(result))
end
