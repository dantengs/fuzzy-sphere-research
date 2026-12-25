using Test, LinearAlgebra, SparseArrays, O5Vector, FuzzySphereCore

@testset "Native O5 Exact-L full multiplicities and tensors" begin
    context=ExactLContext(4)
    exact=Dict(); magnetic=Dict(); isometries=Dict()
    for (q1,q2,parity,L) in ((0,0,0,0),(0,0,0,1),(0,0,0,2),
                           (1,0,1,0),(1,0,1,1),(2,0,0,0),(1,1,0,1))
        key=(q1,q2,parity,L)
        p=prepare_exact_l(4;q1,q2,parity,L,context)
        ms=O5Vector.prepare(4;q1,q2,parity,ry=(-1)^L,terms=context.terms)
        U=exact_l_isometry(p.space,ms.space)
        @test norm(U'*U-I)<2e-11
        @test norm(ms.observables.L2*U-L*(L+1)*U)<2e-10
        @test length(p.space)==count(x->abs(x-L*(L+1))<1e-7,eigvals(Hermitian(Matrix(ms.observables.L2))))
        for (A,B) in zip(p.family.terms,ms.family.terms)
            @test norm(A-A')<2e-10
            @test norm(A-U'*B*U)<2e-10
        end
        @test norm(p.observables.C2-U'*ms.observables.C2*U)<2e-10
        theta=(U1=.197,h1=-.0985)
        sn=lowest_states(at(p.family,theta);nev=min(4,length(p.space)),method=:dense)
        Hms=sum(c*A for (c,A) in zip((1.,-.197,-.0985),ms.family.terms))
        @test sn.E ≈ eigvals(Hermitian(Matrix(U'*Hms*U)))[1:length(sn.E)] atol=2e-10
        exact[key]=p;magnetic[key]=ms;isometries[key]=U
    end
    for (from,to,l,channel,component) in (
        ((0,0,0,0),(0,0,0,1),1,:field,5),
        ((0,0,0,2),(0,0,0,1),1,:field,5),
        ((0,0,0,0),(1,0,1,0),0,:vector,1),
        ((0,0,0,0),(1,0,1,0),0,:vector,2))
        s,t=exact[from],exact[to]
        O=transition(s.space,t.space;l,channel,component)
        Om=transition(magnetic[from].space,magnetic[to].space;l,channel,component,terms=context.terms)
        @test norm(O-isometries[to]'*Om*isometries[from])<2e-10
        reverse=transition(t.space,s.space;l,channel,component)
        @test norm(O-reverse')<2e-10
    end
    s=exact[(0,0,0,0)];t=exact[(0,0,0,1)]
    Gn=generator_candidates(s.space,t.space)
    Gm=generator_candidates(magnetic[(0,0,0,0)].space,magnetic[(0,0,0,1)].space;terms=context.terms)
    for (A,B) in zip(Gn,Gm)
        @test norm(A-isometries[(0,0,0,1)]'*B*isometries[(0,0,0,0)])<2e-10
    end
    tm=build_exact_l_space(4;L=1,M=1,context)
    O0=transition(s.space,t.space;channel=:field,l=1,m=0)
    O1=transition(s.space,tm;channel=:field,l=1,m=1)
    reverse=transition(tm,s.space;channel=:field,l=1,m=-1)
    @test O0 ≈ O1 atol=2e-10
    @test O1' ≈ -reverse atol=2e-10
    @test norm(O1)>1e-3
    # Independent character counts; only tiny single-flavour nullspaces are built.
    n8=ExactLContext(8)
    @test length(build_exact_l_space(8;L=0,context=n8))==10442
    @test length(build_exact_l_space(8;L=1,context=n8))==30011
    @test length(build_exact_l_space(8;L=2,context=n8))==48009
    @test length(build_exact_l_space(8;L=0,q1=1,parity=1,context=n8))==8285
end
