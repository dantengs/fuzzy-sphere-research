using O5Vector, FuzzySphereCore, LinearAlgebra, SparseArrays, Printf
BLAS.set_num_threads(8)
theta=(U1=.197,h1=-.0985)

function check_sector(N,q1,q2,parity,casimir,label,expected)
    ctx=O5Vector.ExactLContext(N)
    t0=time()
    prep=O5Vector.prepare_flavour_hw(N;L=0,M=0,q1,q2,parity,casimir,context=ctx)
    W=prep.W; d=length(prep.space); k=size(W,2)
    # 1. orthonormality
    ortho=norm(W'*W - I)
    # 2. raising-map cross-check: ||E*W||
    E=O5Vector.flavour_raising_map(prep.space)
    eres=norm(E*W)
    # 3. independent nullity: nullity of E'*E
    G=Matrix(E'*E)
    gev=eigvals(Hermitian(G))
    nullity=count(e->abs(e)<1e-8,gev)
    # 4. spectrum subset: compressed H eigenvalues must appear in full spectrum
    cf=prep.full.family.coefficients(theta); Hf=sum(a*Matrix(t) for (a,t) in zip(cf,prep.full.family.terms))
    cc=prep.family.coefficients(theta); Hc=sum(a*Matrix(t) for (a,t) in zip(cc,prep.family.terms))
    evf=eigvals(Hermitian(Hf)); evc=eigvals(Hermitian(Hc))
    worst=0.0
    for e in evc
        dmin=minimum(abs.(evf .- e))
        worst=max(worst,dmin)
    end
    # 5. W sparsity
    nnzw=count(x->abs(x)>1e-12,W)
    ok = (expected<0 || k==expected) && nullity==k && ortho<1e-10 && eres<1e-8 && worst<1e-8
    @printf("N=%d %-8s dim=%d hw=%d (expect %d) Enull=%d  W'W err=%.2e  ||EW||=%.2e  spec-subset worst=%.2e  W nnz=%.1f%%  [%s]  %.0fs\n",
        N,label,d,k,expected,nullity,ortho,eres,worst,100nnzw/(d*max(k,1)),ok ? "PASS" : "FAIL",time()-t0)
    flush(stdout)
    return ok
end

allok=true
for N in (4,5,6,7)
    global allok &= check_sector(N,0,0,0,0.0,"neutral",-1)
    global allok &= check_sector(N,1,0,1,2.0,"charged",-1)
end
global allok &= check_sector(8,0,0,0,0.0,"neutral",209)
global allok &= check_sector(8,1,0,1,2.0,"charged",371)
println(allok ? "ALL PASS" : "SOME FAILED")




