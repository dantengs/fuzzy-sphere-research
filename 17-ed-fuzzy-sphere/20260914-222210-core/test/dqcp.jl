# Run from repository root with: julia --compiled-modules=no test/dqcp.jl
include(joinpath(@__DIR__,"..","scripts","load.jl"))
using FuzzySphereCore
using Test, LinearAlgebra, Random, SO5DQCP

@testset "DQCP four-flavour exact-L affine action" begin
    for N in (4,6)
        s=build_sector(N); f=affine_family(s;compact=true)
        @test s.dim==(N==4 ? 26 : 556)
        @test size(f.terms[1],1)==(N==4 ? 9 : 75)
        H=at(f,-0.915); x=randn(MersenneTwister(N),size(H,1)); y=H*x
        @test y ≈ f.terms[1]*x-0.915*(f.terms[2]*x) atol=2e-11
        mul!(y,H,x)
        @test (@allocated mul!(y,H,x)) <= 1024
        full_y=copy(H.output)
        @test norm(H.input) ≈ norm(x) atol=1e-11
        generators=SO5DQCP.build_cd8(s.transition_sector)
        for g in generators; @test g*H.input ≈ H.input atol=1e-11; end
        H*y
        @test norm(H.input-full_y)/max(norm(full_y),1)<1e-11
        states=lowest_states(H;nev=4,tol=1e-10)
        @test maximum(states.residuals)<1e-9
        golden=N==4 ? [4.480491492451541,8.065163648896519,11.712451553489418,13.616422577150903] : [7.661140392733609,10.63308781587431,13.5330508530038,15.287942932750356]
        @test states.E ≈ golden atol=1e-10
        H2=action_workspace(H)
        @test H2*x ≈ y
        Hparallel=hamiltonian(s,-0.915;compact=true,parallel=true,isometry=f.isometry)
        @test Hparallel*x ≈ y atol=1e-12
        println((N=N,full=s.dim,compact=size(H,1),energies=states.E,allocations=@allocated(mul!(y,H,x))))
    end
end

# Optional independent legacy implementation oracle, never a runtime dependency.
# Set DQCP_DONOR_DIR to e55410c/exact_l_backend before running.
if haskey(ENV,"DQCP_DONOR_DIR")
    include(joinpath(ENV["DQCP_DONOR_DIR"],"FourTowerCD8.jl"))
    @testset "frozen donor exact-L action and compact spectra" begin
        D=FourTowerCD8.FourTowerDQCP
        for N in (4,6)
            s=build_sector(N); old=D.build_block_lazy_sector(N)
            @test s.dim==old.dim
            x=randn(MersenneTwister(N+10),s.dim)
            for V0 in (-1.1,-0.915,-0.7)
                H=hamiltonian(s,V0)
                truth=D.BlockLazyOperator(old,:Hden)*x+V0*(D.BlockLazyOperator(old,:Hpair)*x)
                @test H*x ≈ truth atol=1e-10
            end
            U=FourTowerCD8.orbit_isometry(FourTowerCD8.compact_projector(FourTowerCD8.build_cd8(old.transition_sector)))
            oldH=FourTowerCD8.CompactOperator(D.BlockLazyOperator(old,:H),U)
            newH=hamiltonian(s,-0.915;compact=true)
            n=size(newH,1); @test n==size(oldH,1)
            M=hcat((oldH*Matrix{Float64}(I,n,n)[:,i] for i in 1:n)...)
            E=eigvals(Symmetric(M))
            got=lowest_states(newH;nev=min(n,6),tol=1e-10)
            @test got.E ≈ E[1:length(got.E)] atol=1e-10
            println((oracle_N=N,action_error=norm(hamiltonian(s,-0.915)*x-D.BlockLazyOperator(old,:H)*x),energy_error=maximum(abs,got.E-E[1:length(got.E)])))
        end
    end
end




