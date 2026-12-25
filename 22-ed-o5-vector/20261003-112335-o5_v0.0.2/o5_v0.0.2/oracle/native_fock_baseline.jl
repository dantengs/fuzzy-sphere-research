#= Independent native six-flavour Fock oracle for bounded N3/N4/N6 validation.

Reads the authoritative density/Laplacian model function, never the candidate
2+2+2 decomposition. N4 projects L exactly by dense L2 in a 142-dimensional
parent space. N6 remains sparse (8772 M0 configurations), with L/C2 measured.
=#
using FuzzifiED,LinearAlgebra,SHA,TOML,Random
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
FuzzifiED.NumThreads=1
BLAS.set_num_threads(1)
const ROOT=normpath(joinpath(@__DIR__,"..",".."))
const SOURCE=joinpath(ROOT,"models","O5Vector","src","O5Vector.jl")
module AuthoritativeModel
using FuzzifiED,LinearAlgebra
end
# Evaluate only the exact source definitions; do not import a different depot's
# O5Vector/FuzzifiED package or substitute the pseudopotential construction.
for expr in Meta.parseall(read(SOURCE,String)).args
    expr isa Expr && expr.head==:module || continue
    for definition in expr.args[end].args
        definition isa Expr || continue
        fn=definition.head==:macrocall && definition.args[end] isa Expr ? definition.args[end] : definition
        fn isa Expr && fn.head==:function || continue
        name=fn.args[1] isa Expr ? fn.args[1].args[1] : fn.args[1]
        name in (:matrix_unit,:model_terms) && Core.eval(AuthoritativeModel,fn)
    end
end

function native_matrix(bs,terms)
    maximum(abs(imag(t.coeff)) for t in terms)<1e-12 || error("complex model requires ComplexF64 matrix")
    OpMat{Float64}(Operator(bs,terms);num_th=1,disp_std=false)
end

function resolve_labels!(vectors,energies,l2,c2)
    first=1
    while first<=length(energies)
        last=first
        while last<length(energies) && abs(energies[last+1]-energies[first])<1e-8
            last+=1
        end
        ids=first:last
        v=vectors[:,ids]
        # ARPACK's returned eigenvectors within an exactly degenerate energy
        # may not be orthogonal. Hermitian symmetry projections require an
        # orthonormal basis, so repair the same span first and reject rank loss.
        orthogonal=svd(v;full=false)
        minimum(orthogonal.S)>1e-8 || error("rank-deficient native energy cluster; coverage incomplete")
        v=orthogonal.U
        ls=eigen(Hermitian(v'*(l2*v)))
        v=v*ls.vectors
        lo=1
        while lo<=length(ids)
            hi=lo
            while hi<length(ids) && abs(ls.values[hi+1]-ls.values[lo])<1e-7;hi+=1;end
            sub=lo:hi
            cs=eigen(Hermitian(v[:,sub]'*(c2*v[:,sub])))
            v[:,sub]=v[:,sub]*cs.vectors
            lo=hi+1
        end
        vectors[:,ids]=v
        first=last+1
    end
end

function run(n;nst=32)
    n in (3,4,6) || error("bounded oracle only permits N=3,4,6")
    started=time()
    terms_run=@timed AuthoritativeModel.model_terms(n)
    terms=terms_run.value
    U1=.197;h1=-.0985
    hterms=SimplifyTerms(terms.density-U1*terms.gradient+h1*terms.field)
    qns=[GetNeQNDiag(6n),GetLz2QNDiag(n,6),
         GetFlavQNDiag(n,6,Dict(1=>1,2=>-1),1),
         GetFlavQNDiag(n,6,Dict(3=>1,4=>-1),2),
         GetFlavQNDiag(n,6,Dict(i=>1 for i in 1:5),0,2)]
    basis_run=@timed Basis(Confs(6n,[n,0,0,0,0],qns;num_th=1,disp_std=false))
    bs=basis_run.value
    assembly_run=@timed (native_matrix(bs,hterms),native_matrix(bs,terms.L2),native_matrix(bs,terms.C2))
    h,l2,c2=assembly_run.value
    println("N=$n native parent_dim=$(bs.dim) H_nnz=$(h.nel)");flush(stdout)
    if n<=4
        exact=eigen(Hermitian(Matrix(l2)))
        q=exact.vectors[:,abs.(exact.values).<1e-9]
        projected=q'*Matrix(h)*q
        solve_run=@timed eigen(Hermitian(projected))
        eigval=solve_run.value.values
        vectors=q*solve_run.value.vectors
        exact_l0_dimension=size(q,2)
    else
        Random.seed!(20261003)
        solve_run=@timed GetEigensystem(h,nst;tol=1e-11,ncv=min(bs.dim,max(100,4nst)),
                                        initvec=randn(bs.dim),num_th=1,disp_std=false)
        rawval,vectors=solve_run.value
        order=sortperm(rawval);vectors=vectors[:,order]
        eigval=[dot(vectors[:,i],h*vectors[:,i]) for i in axes(vectors,2)]
        exact_l0_dimension=-1
    end
    raw_h_residual=maximum(norm(h*vectors[:,i]-eigval[i]*vectors[:,i]) for i in axes(vectors,2))
    raw_orthogonality=norm(vectors'*vectors-I)
    resolve_labels!(vectors,eigval,l2,c2)
    eigval=[dot(vectors[:,i],h*vectors[:,i]) for i in axes(vectors,2)]
    # Measurements and direct residuals use ORIGINAL H, never shifted target.
    l2vals=[dot(vectors[:,i],l2*vectors[:,i]) for i in axes(vectors,2)]
    c2vals=[dot(vectors[:,i],c2*vectors[:,i]) for i in axes(vectors,2)]
    ls=[(sqrt(max(0.,1+4x))-1)/2 for x in l2vals]
    hres=[norm(h*vectors[:,i]-eigval[i]*vectors[:,i]) for i in axes(vectors,2)]
    lres=[norm(l2*vectors[:,i]-l2vals[i]*vectors[:,i]) for i in axes(vectors,2)]
    cres=[norm(c2*vectors[:,i]-c2vals[i]*vectors[:,i]) for i in axes(vectors,2)]
    orth=norm(vectors'*vectors-I)
    passed=maximum(hres)<1e-8 && orth<1e-8
    result=Dict("status"=>passed ? "PASS" : "FAIL","Norb"=>n,"Ne"=>n,"M"=>0,"q1"=>0,"q2"=>0,"parity"=>1,
         "U1"=>U1,"h1"=>h1,"benchmark_only"=>true,"FuzzifiED_version"=>string(pkgversion(FuzzifiED)),
         "model_source"=>SOURCE,"model_source_sha256"=>bytes2hex(sha256(read(SOURCE))),
         "parent_dimension"=>bs.dim,"exact_L0_dimension"=>exact_l0_dimension,"L2_penalty"=>0.0,
         "requested_states"=>nst,"returned_states"=>length(eigval),
         "resolved_L0_indices"=>findall(i->abs(l2vals[i])<1e-7 && lres[i]<1e-7,eachindex(eigval)),
         "energies"=>eigval,"L2_expectations"=>l2vals,"L_estimates"=>ls,"C2_expectations"=>c2vals,
         "H_residuals"=>hres,"L2_residuals"=>lres,"C2_residuals"=>cres,"orthogonality_error"=>orth,
         "raw_H_residual"=>raw_h_residual,"raw_orthogonality_error"=>raw_orthogonality,
         "H_nnz_stored_triangle"=>h.nel,"term_seconds"=>terms_run.time,"basis_seconds"=>basis_run.time,
         "assembly_seconds"=>assembly_run.time,"solve_seconds"=>solve_run.time,
         "term_allocated_bytes"=>terms_run.bytes,"basis_allocated_bytes"=>basis_run.bytes,
         "assembly_allocated_bytes"=>assembly_run.bytes,"solve_allocated_bytes"=>solve_run.bytes,
         "total_seconds"=>time()-started,"process_peak_rss_bytes"=>Sys.maxrss())
    path=joinpath(@__DIR__,"native_n$(n)_k$(length(eigval)).toml")
    open(path,"w") do io;TOML.print(io,result);end
    println("saved ",path," status=",result["status"]," Hres=",maximum(hres)," L2res=",maximum(lres),
            " C2res=",maximum(cres)," orth=",orth," rawHres=",raw_h_residual," rawOrth=",raw_orthogonality);flush(stdout)
    passed || error("native baseline failed explicit residual/orthogonality checks; receipt preserved")
end
n=isempty(ARGS) ? 4 : parse(Int,ARGS[1])
nst=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 32
run(n;nst)
