# Flavour-HW projection: C2-eigenspace vs raising-map nullspace, orthonormality,
# HW property, and Hamiltonian-spectrum containment. Kept to N<=6 for speed;
# the N=8 numbers (209 singlets / 371 vectors) are recorded in
# docs/so5-flavor-compression-20260916.md and were validated by the same checks.
using O5Vector, FuzzySphereCore, LinearAlgebra, Test

@testset "SO(5) flavour highest-weight projection" begin
    theta=(U1=.197,h1=-.0985)
    expected=Dict((0,0.0)=>22, (1,2.0)=>21)  # N=6 singlet / vector counts
    for N in (4,5,6), (q1,casimir,parity,label) in ((0,0.0,0,"neutral"),(1,2.0,1,"charged"))
        ctx=O5Vector.ExactLContext(N)
        prep=O5Vector.prepare_flavour_hw(N;L=0,M=0,q1,q2=0,parity,casimir,context=ctx)
        W=prep.W
        # Orthonormal columns.
        @test norm(W'*W - I) < 1e-10
        # Raising-map cross-check: E nullspace dimension equals the C2-eigenspace
        # dimension and annihilates W.
        E=O5Vector.flavour_raising_map(prep.space)
        G=Matrix(E'*E)
        gev=eigvals(Hermitian(G))
        @test count(e->abs(e)<1e-8,gev)==size(W,2)
        @test norm(E*W) < 1e-10
        # Root matrices satisfy the defining commutation relation.
        for alpha in ((1,0),(0,1),(1,1),(1,-1))
            R=O5Vector.flavour_root_matrix(alpha)
            Q1=diagm(0=>ComplexF64[1,-1,0,0,0,0]); Q2=diagm(0=>ComplexF64[0,0,1,-1,0,0])
            @test norm(Q1*R-R*Q1-alpha[1]*R) < 1e-12
            @test norm(Q2*R-R*Q2-alpha[2]*R) < 1e-12
        end
        # Compressed spectrum is contained in the full-sector spectrum.
        cf=prep.full.family.coefficients(theta)
        Hf=sum(a*Matrix(t) for (a,t) in zip(cf,prep.full.family.terms))
        cc=prep.family.coefficients(theta)
        Hc=sum(a*Matrix(t) for (a,t) in zip(cc,prep.family.terms))
        evf=eigvals(Hermitian(Hf)); evc=eigvals(Hermitian(Hc))
        @test maximum(minimum(abs.(evf .- e)) for e in evc) < 1e-9
        # N=6 anchor counts from the C2 measurement.
        if N==6
            @test size(W,2)==expected[(q1,casimir)]
        end
    end
end
