using KrylovKit, LinearAlgebra, Random, TOML, Test
BLAS.set_num_threads(1)
@eval KrylovKit begin
    const trace_rows=Dict{String,Any}[]
    function record_repair_invariants(fact,locked,A,numiter)
        V=hcat(basis(fact).basis...)
        Q=isempty(locked) ? zeros(eltype(V),size(V,1),0) : hcat(locked.basis...)
        AV=A*V
        PAV=AV-Q*(Q'*AV)
        E=PAV-V*Matrix(rayleighquotient(fact))
        E[:,end]-=residual(fact)
        nr=norm(residual(fact))
        push!(trace_rows,Dict("iteration"=>numiter,"k"=>length(fact),"locked"=>length(locked),
            "locked_active_overlap"=>norm(Q'*V),"locked_orthogonality"=>norm(Q'*Q-I),
            "active_orthogonality"=>norm(V'*V-I),"projected_relation_error"=>norm(E),
            "beta"=>nr,"normalized_residual_overlap"=>nr>0 ? norm(Q'*residual(fact))/nr : 0.0))
    end
end
source=read(joinpath(@__DIR__,"KrylovKit.jl","src","eigsolve","lockedlanczos.jl"),String)
source=source[first(findfirst("function eigsolve(",source)):end]
source=replace(source,"function eigsolve("=>"function traced_eigsolve(";count=1)
source=replace(source,"        nlocked = length(locked)"=>
    "        nlocked = length(locked)\n        record_repair_invariants(fact,locked,A,numiter)";count=1)
Base.include_string(KrylovKit,source,"traced_candidate.jl")
summary=Dict{String,Any}[]
@testset "Internal invariants" begin
    d=collect(1.0:64.0)
    Q=Matrix(qr(randn(MersenneTwister(93),ComplexF64,64,64)).Q)
    for (name,A,which) in (("diagonal",Diagonal(d),:SR),
            ("complex_LM",Q*Diagonal(d.-30.25)*Q',:LM),
            ("complex_shift",Q*Diagonal(d.+1000)*Q',:SR))
        empty!(KrylovKit.trace_rows)
        x=normalize(randn(MersenneTwister(42),eltype(A),64))
        D,V,info=KrylovKit.traced_eigsolve(A,x,24,which,
            LockedLanczos(krylovdim=12,tol=1e-10,maxiter=1000,verbosity=0))
        rows=copy(KrylovKit.trace_rows)
        maxmetric(key)=maximum(row[key] for row in rows)
        row=Dict("case"=>name,"locked_active_max"=>maxmetric("locked_active_overlap"),
            "locked_orth_max"=>maxmetric("locked_orthogonality"),
            "active_orth_max"=>maxmetric("active_orthogonality"),
            "relation_error_max"=>maxmetric("projected_relation_error"),
            "residual_locked_overlap_max"=>maxmetric("normalized_residual_overlap"),
            "max_active_dimension"=>maximum(r["k"] for r in rows),
            "max_locked"=>maximum(r["locked"] for r in rows))
        push!(summary,row); println(row);flush(stdout)
        open(joinpath(@__DIR__,"trace_"*name*".toml"),"w") do io
            TOML.print(io,Dict("trace"=>rows);sorted=true)
        end
        @test row["locked_active_max"] < 1e-10
        @test row["locked_orth_max"] < 1e-10
        @test row["active_orth_max"] < 1e-10
        @test row["relation_error_max"] < 1e-11*norm(A)
        @test row["residual_locked_overlap_max"] < 1e-10
        @test row["max_active_dimension"] <= 12
        @test row["max_locked"] > 12
    end
end
open(joinpath(@__DIR__,"invariant_summary.toml"),"w") do io
    TOML.print(io,Dict("cases"=>summary);sorted=true)
end
