using O5Vector, FuzzySphereCore, LinearAlgebra, SparseArrays, Printf
BLAS.set_num_threads(8)
theta=(U1=.197,h1=-.0985)
allok=true
for (N,q1,parity,casimir,label) in ((6,0,0,0.0,"neutral"),(6,1,1,2.0,"charged"),
                                    (7,0,0,0.0,"neutral"),(7,1,1,2.0,"charged"),
                                    (8,0,0,0.0,"neutral"))
    ctx=O5Vector.ExactLContext(N)
    prep=O5Vector.prepare_exact_l(N;L=0,M=0,q1,q2=0,parity,context=ctx)
    t0=time()
    it=O5Vector.flavour_hw_isometry_iter(prep.space;casimir,C2=prep.observables.C2,tol=1e-13)
    Wi=it.W
    # dense reference (N<=8 feasible)
    de=O5Vector.flavour_hw_isometry(prep.space;casimir,C2=prep.observables.C2)
    Wd=de.W
    same_dim = size(Wi,2)==size(Wd,2)
    # principal angles between the two subspaces: Wd' Wi should have all singular values ~1
    sv = svdvals(Wd' * Wi)
    subspace_err = 1 - minimum(sv)
    # raising map annihilation
    E=O5Vector.flavour_raising_map(prep.space)
    eres=norm(E*Wi)
    # ED in compressed space via SubspaceAction vs dense compressed spectrum
    Hfull=sum(a*t for (a,t) in zip(prep.family.coefficients(theta),prep.family.terms))
    S=O5Vector.SubspaceAction(Hfull,Wi)
    sol=lowest_states(S;nev=min(6,size(Wi,2)),tol=1e-10)
    Hc=Wd'*(Hfull*Wd)
    evd=eigvals(Hermitian(Matrix(Hc)))[1:length(sol.E)]
    ediff=maximum(abs.(sol.E .- evd))
    ok = same_dim && subspace_err<1e-8 && eres<1e-8 && ediff<1e-8
    global allok &= ok
    @printf("N=%d %-8s iter_dim=%d dense_dim=%d deg=%d probe=%d  subspace_err=%.2e ||EW||=%.2e ED_diff=%.2e residual=%.2e [%s] %.0fs\n",
        N,label,size(Wi,2),size(Wd,2),it.degree,it.probe,subspace_err,eres,ediff,it.residual,(ok ? "PASS" : "FAIL"),time()-t0)
    flush(stdout)
end
println(allok ? "ALL PASS" : "SOME FAILED")

