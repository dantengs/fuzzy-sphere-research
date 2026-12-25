using Test, LinearAlgebra
include("direct.jl")
using .SO5DirectFock
const D=SO5DirectFock

@testset "physical Fock CAR" begin
    for s in UInt64(0):UInt64(255), i in 0:7, j in 0:7
        lhs=Dict{UInt64,Int}()
        for ops in (((false,i),(true,j)),((true,j),(false,i)))
            t,z=car(s,ops)
            z==0 || (lhs[t]=get(lhs,t,0)+z)
        end
        filter!(p->p.second!=0,lhs)
        @test lhs==(i==j ? Dict(s=>1) : Dict{UInt64,Int}())
    end
end

@testset "direct coupled target" begin
    expected=[11.25866949762831,14.325675977214148,
              15.624067052678777,19.804987472478775]
    @test character_singlet_dimension(2,2)==1
    @test character_singlet_dimension(4,2)==6
    for (N,singlet_dim,Cplus_dim) in ((2,1,1),(4,6,4))
        B,meta=build_target(N)
        @test meta.singlet_rank==singlet_dim
        @test meta.target_rank==Cplus_dim
        @test meta.stored_fock_states>0
        result=validate_target(B,N;reference=N==4 ? expected : nothing)
        @test maximum(values(result.checks))<2e-10
        if N==4
            @test maximum(abs.(result.energies-expected))<2e-12
            hdterms=D.quartics(N,:density)
            raw_hd=[D.dot_sparse(B[i],D.apply_terms(B[j],hdterms))
                    for i in eachindex(B),j in eachindex(B)]
            checked,defect=D.checked_hermitian(raw_hd;label="Hd")
            @test defect<2e-10
            @test norm(checked-raw_hd)<2e-10
            corrupted=copy(raw_hd)
            corrupted[1,2]+=1e-3
            @test_throws ArgumentError D.checked_hermitian(corrupted;label="Hd")
            full,_=build_target(N;Cplus=false)
            C=[D.dot_sparse(a,D.C_action(b,N)) for a in full,b in full]
            @test norm(C-C')<1e-10
            @test norm(C*C-I)<1e-10
            @test count(>(0.0),eigvals(Symmetric(C)))==4
            @test count(<(0.0),eigvals(Symmetric(C)))==2
        end
    end
end
