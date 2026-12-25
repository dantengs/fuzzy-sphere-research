using O5Vector

@testset "Six-flavour O(5), Ne=Norb" begin
    theta=(U1=0.197,h1=-0.0985)
    reference=Dict(
        4 => [0.1378587856215972,0.2268160211454012,0.22681602114540136,
              0.24440436211832223,0.34845085419120514,0.3519017560533896],
        6 => [0.24416437611872768,0.3131142225082128,0.3131142225082242,
              0.33166038682115595,0.4125779745446173,0.415365400009184])
    for N in (4,6)
        terms=O5Vector.model_terms(N)
        p=O5Vector.prepare(N;terms)
        @test length(p.space)==(N==4 ? 78 : 4450)
        @test p.space.basis.cfs.no==6N
        H=at(p.family,theta)
        explicit=p.family.terms[1]-theta.U1*p.family.terms[2]+theta.h1*p.family.terms[3]
        probe=randn(ComplexF64,length(p.space),3)
        @test apply(H,probe) ≈ explicit*probe atol=1e-12
        @test all(ishermitian,p.family.terms)
        @test all(A->all(j->issorted(A.rowval[A.colptr[j]:A.colptr[j+1]-1]),
                         axes(A,2)),p.family.terms)
        s=lowest_states(H;nev=6,tol=1e-9)
        @test s.E ≈ reference[N] atol=2e-8
        @test maximum(s.residuals)<1e-9
        # The degenerate T2 pair may rotate. Check the whole subspace action.
        expected_L2=[0.,0.,0.,0.,6.,6.]
        expected_C2=[0.,5.,5.,0.,0.,5.]
        @test norm(p.observables.L2*s.V-s.V*Diagonal(expected_L2))<1e-6
        @test norm(p.observables.C2*s.V-s.V*Diagonal(expected_C2))<1e-6
        target=O5Vector.prepare(N;ry=-1,terms)
        @test length(target.space)==(N==4 ? 64 : 4322)
        t=lowest_states(at(target.family,theta);nev=6,tol=1e-9)
        O=O5Vector.transition(p.space,target.space;channel=:field,l=1,terms)
        reverse=O5Vector.transition(target.space,p.space;channel=:field,l=1,terms)
        @test O ≈ reverse' atol=1e-12
        M=matrix_elements(O,s,t)
        @test norm(M)>0.05
        @test M ≈ t.V'*O*s.V atol=1e-12
        # Add a second insertion to the same states; total density l=1 is a
        # conserved angular momentum component and vanishes between these sectors.
        D=O5Vector.transition(p.space,target.space;channel=:density,l=1,terms)
        @test norm(matrix_elements(D,s,t))<1e-10
        if N==4
            v=O5Vector.prepare(N;q1=1,parity=1,terms)
            vs=lowest_states(at(v.family,theta);nev=6,tol=1e-10)
            A=O5Vector.transition(p.space,v.space;channel=:vector,component=1,l=0,terms)
            B=O5Vector.transition(p.space,v.space;channel=:vector,component=2,l=0,terms)
            @test norm(A)>0.4
            @test B ≈ -im*A atol=1e-12
            @test abs(matrix_elements(A,s,vs)[1,1])>0.1
            @test norm(v.observables.C2*vs.V[:,1]-2vs.V[:,1])<1e-8
            @test_throws ArgumentError O5Vector.transition(p.space,v.space;m=1,terms)
        end
    end
end
