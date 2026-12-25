using KrylovKit, LinearAlgebra, Random, TOML
BLAS.set_num_threads(1)
const ROOT = @__DIR__
mkpath(joinpath(ROOT,"results"))
const SOURCE = normpath(joinpath(ROOT,"..","paper_2609_35960_readonly_20260930","public_KrylovKit","src","eigsolve","lockedlanczos.jl"))

# Add audit-only functions to this process, without touching the loaded package files.
@eval KrylovKit begin
    const audit_mode = Ref(:original)
    const audit_rows = Dict{String,Any}[]
    function audit_project!(fact,locked,orth)
        isempty(locked) && return
        fact.r, = orthogonalize!!(fact.r,locked,orth)
        fact.βs[fact.k] = norm(fact.r)
    end
    function audit_record(fact,locked,values,A,phase,iteration)
        isempty(locked) && return
        V=hcat(basis(fact).basis...); Q=hcat(locked.basis...)
        nr=norm(residual(fact))
        overlap=norm(Q'*V)
        roverlap=nr>0 ? norm(Q'*residual(fact))/nr : 0.0
        qr=maximum(norm(apply(A,locked[i])-values[i]*locked[i]) for i in eachindex(values))
        aliases=sum(v===q for v in basis(fact).basis for q in locked.basis)
        push!(audit_rows,Dict("phase"=>phase,"iteration"=>iteration,"k"=>length(fact),
            "nlocked"=>length(locked),"locked_active_overlap"=>overlap,
            "locked_normalized_residual_overlap"=>roverlap,"locked_original_residual_max"=>qr,
            "locked_orthogonality"=>norm(Q'*Q-I),"active_orthogonality"=>norm(V'*V-I),
            "locked_active_aliases"=>aliases))
    end
end
text=read(SOURCE,String)
text=text[first(findfirst("function eigsolve(",text)):end]
text=replace(text,"function eigsolve("=>"function audit_eigsolve(";count=1)
text=replace(text,"        nlocked = length(locked)\n"=>"        nlocked = length(locked)\n        audit_record(fact,locked,lockedvalues,A,\"loop\",numiter)\n";count=1)
text=replace(text,"            fact = expand!(iter, fact; verbosity = alg.verbosity)"=>
    "            fact = expand!(iter, fact; verbosity = alg.verbosity)\n            if audit_mode[] in (:expand_only,:both)\n                audit_project!(fact,locked,alg.orth)\n            end")
text=replace(text,"            fact = shrink!(fact, keep; verbosity = alg.verbosity)"=>
    "            fact = shrink!(fact, keep; verbosity = alg.verbosity)\n            audit_record(fact,locked,lockedvalues,A,\"restart_before_projection\",numiter)\n            if audit_mode[] in (:restart_only,:both)\n                audit_project!(fact,locked,alg.orth)\n            end")
write(joinpath(ROOT,"instrumented_function.jl"),text)
Base.include_string(KrylovKit,text,"instrumented_function.jl")

function run_case(name,A,mode;shift=0.0,howmany=24,kdim=12)
    KrylovKit.audit_mode[]=mode;empty!(KrylovKit.audit_rows)
    x=normalize(randn(MersenneTwister(42),size(A,1)))
    alg=LockedLanczos(krylovdim=kdim,maxiter=600,tol=1e-10,tol_lock=1e-13,verbosity=0)
    D,V,info=KrylovKit.audit_eigsolve(A,x,howmany,:SR,alg)
    W=hcat(V...);exact=eigvals(Hermitian(Matrix(A)))
    actual=[norm(A*v-d*v) for (d,v) in zip(D,V)]
    info_error=[norm(A*V[i]-D[i]*V[i]-info.residual[i]) for i in eachindex(D)]
    row=Dict("mode"=>string(mode),"shift"=>shift,"requested"=>howmany,"krylovdim"=>kdim,
        "reported_converged"=>info.converged,"returned"=>length(D),"values"=>D,
        "energy_error"=>maximum(abs.(D-exact[1:length(D)])),"actual_residuals"=>actual,
        "actual_residual_max"=>maximum(actual),"reported_residuals"=>info.normres,
        "residual_vector_error_max"=>maximum(info_error),"orthogonality"=>norm(W'*W-I),
        "numops"=>info.numops,"numiter"=>info.numiter,"trace"=>copy(KrylovKit.audit_rows))
    open(joinpath(ROOT,"results",name*".toml"),"w") do io; TOML.print(io,row;sorted=true);end
    println(name," residual=",maximum(actual)," orth=",row["orthogonality"]," error=",row["energy_error"]);flush(stdout)
end

for mode in (:original,:restart_only,:expand_only,:both)
    run_case("positive_$(mode)",Diagonal(collect(1.0:64.0)),mode)
end
run_case("negative_original",Diagonal(collect(1.0:64.0).-1000),:original;shift=-1000.0)
# A rotated matrix tests that the diagnosis does not depend on coordinate-diagonal input.
Q=Matrix(qr(randn(MersenneTwister(92),64,64)).Q)
rot=Q*Diagonal(collect(1.0:64.0))*Q'
run_case("rotated_original",rot,:original)
run_case("rotated_both",rot,:both)
println("AUDIT_COMPLETE")
