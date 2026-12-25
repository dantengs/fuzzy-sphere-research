using Test, LinearAlgebra, SparseArrays, O5Vector, FuzzySphereCore

# Run with --threads=4 to exercise the worker route. Separate contexts make the
# comparison include previously unseen local RMEs and angular coefficients.
@testset "O5 column-parallel native assembly" begin
    serial=ExactLContext(4); threaded=ExactLContext(4)
    a=Dict();b=Dict()
    for (L,M,q1,parity) in ((0,0,0,0),(1,0,0,0),(2,0,0,0),(0,0,1,1),
                           (1,1,0,0),(1,-1,0,0),(1,0,1,1))
        key=(L,M,q1,parity)
        p=prepare_exact_l(4;L,M,q1,parity,context=serial,parallel=false)
        q=prepare_exact_l(4;L,M,q1,parity,context=threaded,parallel=true)
        a[key]=p;b[key]=q
        @test p.space.states==q.space.states
        for (A,B) in zip(p.family.terms,q.family.terms)
            @test A ≈ B atol=2e-12 rtol=2e-12
            @test norm(B-B')<2e-11
        end
        @test p.observables.C2 ≈ q.observables.C2 atol=2e-11 rtol=2e-12
        @test p.observables.L2==q.observables.L2
        theta=(U1=.197,h1=-.0985)
        es=lowest_states(at(p.family,theta);nev=min(length(p.space),6),method=:dense)
        ep=lowest_states(at(q.family,theta);nev=min(length(q.space),6),method=:dense)
        @test es.E ≈ ep.E atol=2e-12 rtol=2e-12
    end
    source=(0,0,0,0);target=(1,0,0,0)
    gs=O5Vector.generator_candidates(a[source].space,a[target].space;parallel=false)
    gp=O5Vector.generator_candidates(b[source].space,b[target].space;parallel=true)
    for (A,B) in zip(gs,gp)
        @test A ≈ B atol=2e-11 rtol=2e-12
    end
    # Compare all spherical q, a general L=2 -> L=1 channel, and genuinely complex
    # charged-vector components. Selection rules and Hermitian phases are retained.
    for m in (-1,0,1)
        target=(1,m,0,0)
        A=transition(a[source].space,a[target].space;channel=:field,l=1,m,parallel=false)
        B=transition(b[source].space,b[target].space;channel=:field,l=1,m,parallel=true)
        @test A ≈ B atol=2e-12 rtol=2e-12
    end
    A=transition(a[(2,0,0,0)].space,a[(1,0,0,0)].space;channel=:density,l=1,parallel=false)
    B=transition(b[(2,0,0,0)].space,b[(1,0,0,0)].space;channel=:density,l=1,parallel=true)
    @test A ≈ B atol=2e-12 rtol=2e-12
    for component in (1,2), (target,l) in (((0,0,1,1),0),((1,0,1,1),1))
        A=transition(a[source].space,a[target].space;channel=:vector,component,l,parallel=false)
        B=transition(b[source].space,b[target].space;channel=:vector,component,l,parallel=true)
        @test A ≈ B atol=2e-12 rtol=2e-12
        @test norm(B)>1e-8
    end
    # Explicit num_th=1 must retain the serial reference even in a threaded process.
    p=b[source]
    @test exact_operator(p.space,p.space,p.terms.density,0;parallel=true,num_th=1) ≈
        a[source].family.terms[1] atol=2e-12 rtol=2e-12
    @test_throws ArgumentError exact_operator(p.space,p.space,p.terms.density,0;num_th=0)
end
