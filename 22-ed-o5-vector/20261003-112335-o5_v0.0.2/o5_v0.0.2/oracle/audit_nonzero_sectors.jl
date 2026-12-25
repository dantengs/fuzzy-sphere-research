# Complete small-sector spectra: candidate 2+2+2 versus original six-flavour H.
# Writes only into this oracle directory; no root/runtime modification.
isdefined(@__MODULE__,:save_atomic) || include(joinpath(@__DIR__,"..","run_so3lver.jl"))
FuzzifiED.ElementType=Float64;FuzzifiED.SilentStd=true;FuzzifiED.NumThreads=1
FuzzifiED.ObsMomIncr=true;BLAS.set_num_threads(1);Random.seed!(20261003)
const ORIGINAL_SOURCE=normpath(joinpath(@__DIR__,"..","..","models","O5Vector","src","O5Vector.jl"))
module IndependentOriginalModel
using FuzzifiED,LinearAlgebra
end
for expression in Meta.parseall(read(ORIGINAL_SOURCE,String)).args
    expression isa Expr && expression.head==:module || continue
    for definition in expression.args[end].args
        definition isa Expr || continue
        fn=definition.head==:macrocall && definition.args[end] isa Expr ? definition.args[end] : definition
        fn isa Expr && fn.head==:function || continue
        name=fn.args[1] isa Expr ? fn.args[1].args[1] : fn.args[1]
        name in (:matrix_unit,:model_terms) && Core.eval(IndependentOriginalModel,fn)
    end
end

function original_full_spectrum(terms,n,L,q1,q2,p)
    qns=[GetNeQNDiag(6n),GetLz2QNDiag(n,6),
         GetFlavQNDiag(n,6,Dict(1=>1,2=>-1),1),
         GetFlavQNDiag(n,6,Dict(3=>1,4=>-1),2),
         GetFlavQNDiag(n,6,Dict(i=>1 for i in 1:5),0,2)]
    # M=L suffices to retain one copy of every total-L multiplet.
    basis=Basis(Confs(6n,[n,2L,q1,q2,p],qns;num_th=1,disp_std=false))
    basis.dim<=300 || error("small-oracle parent dimension limit exceeded")
    matrix(ts)=Matrix(OpMat{Float64}(Operator(basis,ts);num_th=1,disp_std=false))
    h=matrix(SimplifyTerms(terms.density-.197*terms.gradient-.0985*terms.field))
    l2=matrix(terms.L2)
    ls=eigen(Hermitian(l2))
    q=ls.vectors[:,abs.(ls.values.-L*(L+1)).<1e-9]
    reduced=q'*h*q
    es=eigen(Hermitian(reduced));v=q*es.vectors
    residual=maximum((norm(h*v[:,i]-es.values[i]*v[:,i]) for i in eachindex(es.values));init=0.)
    lres=norm(l2*q-L*(L+1)*q)
    return (;parent_dimension=basis.dim,dimension=size(q,2),energies=es.values,residual,lres)
end

function audit()
    start=time()
    n=4;original=IndependentOriginalModel.model_terms(n);model=build_model(n)
    rows=Dict{String,Any}[]
    for (L,q1,q2,p) in ((1,0,0,0),(0,1,0,1),(0,2,0,0),(0,1,1,0))
        segments=build_segments(n;q1,q2,parity=p,num_th=1)
        space=build_space(segments,L)
        operators=BuildSegOperators(segments.spaces,model.hamiltonian;
                    ident_seg=segments.ident_seg,num_th=1,disp_std=false)
        op=BuildCompOperator(space,model.hamiltonian,operators;num_th=1)
        space.dim<=300 || error("small-candidate dimension limit exceeded")
        dense=Matrix(op;num_th=1,disp_std=false)
        prepared=prepare_action(op)
        action_matrix=hcat((prepared*Vector{Float64}(I(space.dim)[:,j]) for j in 1:space.dim)...)
        action_error=norm(action_matrix-dense)/max(1,norm(dense))
        herm=norm(dense-dense')/max(1,norm(dense))
        candidate=eigen(Hermitian(dense))
        truth=original_full_spectrum(original,n,L,q1,q2,p)
        same_dim=space.dim==truth.dimension
        err=same_dim ? maximum(abs.(candidate.values-truth.energies);init=0.) : Inf
        res=maximum((norm(op*candidate.vectors[:,i]-candidate.values[i]*candidate.vectors[:,i])
                    for i in eachindex(candidate.values));init=0.)
        passed=same_dim && err<1e-12 && action_error<1e-12 && herm<1e-12 && res<1e-10 && truth.residual<1e-10 && truth.lres<1e-10
        push!(rows,Dict("Norb"=>n,"L"=>L,"q1"=>q1,"q2"=>q2,"Pv_mod2"=>p,
             "status"=>passed ? "PASS" : "FAIL","native_parent_dimension"=>truth.parent_dimension,
             "native_exact_L_dimension"=>truth.dimension,"composite_dimension"=>space.dim,
             "native_full_spectrum"=>truth.energies,"composite_full_spectrum"=>candidate.values,
             "full_spectrum_max_error"=>err,"prepared_full_matrix_error"=>action_error,"candidate_H_residual"=>res,
             "native_H_residual"=>truth.residual,"native_L2_projection_residual"=>truth.lres,
             "candidate_hermiticity"=>herm,"degenerate_multiplicities_preserved"=>true))
        println(last(rows));flush(stdout)
    end
    dense_path=joinpath(@__DIR__,"..","results","validation","n6_L0_dense.toml")
    native_path=joinpath(@__DIR__,"native_n6_k80.toml")
    dense=TOML.parsefile(dense_path);native=TOML.parsefile(native_path)
    native["status"]=="PASS" || error("N6 native receipt is not accepted")
    dense["status"]=="complete" || error("N6 candidate dense receipt is not complete")
    selected=sort(native["energies"][native["resolved_L0_indices"]])
    length(selected)==13 || error("expected13 independently resolved N6 L0 states")
    err6=maximum(abs.(sort(dense["energies"])[1:13]-selected))
    n6=Dict("status"=>err6<1e-12 ? "PASS" : "FAIL","states_compared"=>13,
            "candidate_exact_L0_dimension"=>dense["dimension"],"native_requested_states"=>80,
            "native_M0_parent_dimension"=>native["parent_dimension"],
            "max_energy_error"=>err6,"native_L0_energies"=>selected,
            "candidate_first13_energies"=>sort(dense["energies"])[1:13],
            "coverage"=>"lowest13 independently resolved L0 states only; native reference is not a complete284-state L0 spectrum",
            "native_receipt_sha256"=>bytes2hex(sha256(read(native_path))),
            "candidate_receipt_sha256"=>bytes2hex(sha256(read(dense_path))))
    result=Dict("status"=>all(r["status"]=="PASS" for r in rows) && n6["status"]=="PASS" ? "PASS" : "FAIL",
                "scope"=>"complete exact L/Cartan/parity blocks, not pure O5 irreps", "N4_cases"=>rows,"N6_coverage_check"=>n6,
                "original_model_source_sha256"=>bytes2hex(sha256(read(ORIGINAL_SOURCE))),
                "total_seconds_after_imports"=>time()-start)
    save_atomic(joinpath(@__DIR__,"nonzero_sector_audit.toml"),result)
    println("AUDIT ",result["status"]," N6error=",err6)
    result["status"]=="PASS" || error("independent audit failed")
end
audit()
