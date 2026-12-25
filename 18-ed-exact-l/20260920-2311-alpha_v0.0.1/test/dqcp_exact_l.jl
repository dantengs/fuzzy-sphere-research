using FuzzySphereCore,SO5DQCP,LinearAlgebra,Random,Test
BLAS.set_num_threads(1)
mat(A)=apply(A,Matrix{Float64}(I,size(A,2),size(A,2)))
@testset "DQCP general exact L and characters" begin
    for L in 0:3
        s=build_sector(4;two_L=2L); H=hamiltonian(s,-0.915); M=mat(H)
        @test norm(M-M')<1e-10
        for sign in (-1,1)
            U=compact_isometry(s;C=sign)
            if U.compact_dimension>0
                C=hamiltonian(s,-0.915;compact=true,isometry=U)
                x=randn(MersenneTwister(L),size(C,1)); y=C*x; full_y=copy(C.output)
                @test norm(C.input)≈norm(x) atol=1e-11
                generators=SO5DQCP.build_cd8(s.transition_sector)
                @test generators.C*C.input≈sign*C.input atol=1e-10
                for g in (generators.X1,generators.X2,generators.X)
                    @test g*C.input≈C.input atol=1e-10
                end
                C*y
                @test norm(C.input-full_y)<1e-9
            end
            println((L=L,C=sign,full=s.dim,compact=U.compact_dimension,hermiticity=norm(M-M')))
        end
    end
    s=build_sector(4;two_L=2)
    @test compact_isometry(s;C=-1).compact_dimension>0
    for L in 0:1
        s=build_sector(4;two_L=2L,q1=1,q2=1)
        for sign in (-1,1), xs in (-1,1)
            U=compact_isometry(s;C=sign,X=xs)
            U.compact_dimension==0 && continue
            A=hamiltonian(s,-0.915;compact=true,isometry=U)
            x=randn(MersenneTwister(2),size(A,1)); y=A*x; fy=copy(A.output); A*y
            @test norm(A.input-fy)<1e-9
        end
    end
end
@testset "Tensor Wigner–Eckart, selection and workspace" begin
    a=build_sector(4;two_L=0); b=build_sector(4;two_L=2)
    weights=(1.0,0.2,-0.3,0.5)
    O=density_tensor(a,b;two_rank=2,flavour_weights=weights)
    R=density_reduced(a,b;two_rank=2,flavour_weights=weights)
    @test mat(O)≈mat(R)/sqrt(3) atol=1e-10
    rev=density_tensor(b,a;two_rank=2,flavour_weights=weights)
    @test mat(O)'≈-mat(rev) atol=1e-10
    zero=density_tensor(a,b;two_rank=0)
    @test iszero(norm(mat(zero)))
    @test mat(density_tensor(a,a;two_rank=0))≈-4I atol=1e-10
    x=randn(MersenneTwister(9),a.dim); y=O*x; mul!(y,O,x)
    @test (@allocated mul!(y,O,x))<=1024
    @test action_workspace(O)*x≈y atol=1e-11
end
isdefined(@__MODULE__,:DQCPFockOracle) || include("dqcp_fock_oracle.jl")
@testset "Mandatory independent small-N Fock exact L" begin
    sectors=Dict(L=>build_sector(4;two_L=2L) for L in 0:3)
    trees=Dict(L=>DQCPFockOracle.isometry(sectors[L]) for L in 0:3)
    for L in 0:3
        b,U=trees[L]; s=sectors[L]
        Hd,Hp=DQCPFockOracle.hamiltonian_components(4,b)
        den=U'*Hd*U; pair=U'*Hp*U; fock=den-0.915pair
        M=mat(hamiltonian(s,-0.915))
        @test s.dim==length(DQCPFockOracle.fock_basis(4,8,2L))-length(DQCPFockOracle.fock_basis(4,8,2L+2))
        @test mat(SO5DQCP.BlockAction(s,1.0,0.0))≈den atol=1e-10
        @test mat(SO5DQCP.BlockAction(s,0.0,1.0))≈pair atol=1e-10
        @test M≈fock atol=1e-10
        @test eigvals(Symmetric(M))≈eigvals(Symmetric(fock)) atol=1e-10
        @test U'*U≈I atol=1e-10
        @test norm(DQCPFockOracle.raising(4,b,DQCPFockOracle.fock_basis(4,8,2L+2))*U)<1e-10
        println((L=L,fock_error=norm(M-fock)))
    end
    weights=(1.0,0.2,-0.3,0.5)
    for (Li,Lo,k) in ((0,1,1),(1,2,1),(2,1,1),(1,1,2),(0,2,2))
        bs,Us=trees[Li]; bt,Ut=trees[Lo]
        O=density_tensor(sectors[Li],sectors[Lo];two_rank=2k,flavour_weights=weights)
        fock=Ut'*DQCPFockOracle.density(bs,bt,4,2k,2(Lo-Li),weights)*Us
        @test mat(O)≈fock atol=1e-10
        println((Li=Li,Lo=Lo,rank=k,tensor_fock_error=norm(mat(O)-fock)))
    end
end
@testset "Native block and common projected action hooks" begin
    a=build_sector(4;two_L=2)
    blocks=[(out_group=i,in_group=i,coefficient=1.0,
      R13=Matrix{Float64}(I,g.dim13,g.dim13),R24=Matrix{Float64}(I,g.dim24,g.dim24)) for (i,g) in enumerate(a.groups)]
    @test mat(tensor_from_blocks(a,a,blocks;two_rank=0))≈I atol=1e-12
    rb=[merge(b,(two_rank13=0,two_rank24=0,
      R13=sqrt(a.groups[b.in_group].key[5]+1.0)*b.R13,
      R24=sqrt(a.groups[b.in_group].key[6]+1.0)*b.R24)) for b in blocks]
    @test mat(coupled_tensor(a,a,rb;two_rank=0))≈sqrt(3)*I atol=1e-11
    src=build_sector(4;two_L=0); U=compact_isometry(src;C=1); V=compact_isometry(a;C=-1)
    O=density_tensor(src,a;two_rank=2,flavour_weights=(1.0,-1.0,-1.0,1.0))
    P=IsometryAction(O,U,V)
    x=randn(MersenneTwister(7),size(U,2)); y=P*x
    @test U'*(U*x)≈x atol=1e-11
    @test y≈V'*(O*(U*x)) atol=1e-11
    @test mat(O')≈mat(O)' atol=1e-11
    @test mat(P')≈mat(P)' atol=1e-11
    @test action_workspace(P)*x≈y atol=1e-11
end


