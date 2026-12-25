using KrylovKit, LinearAlgebra, Random, TOML, Test
BLAS.set_num_threads(1)
const results = Dict{String,Any}[]

function run_case(name, A; k=24, m=12, tol=1e-10, tol_lock=tol/1000,
                  which=:SR, x=nothing, success=true, energy=true, maxiter=1000)
    isnothing(x) && (x = normalize(randn(MersenneTwister(42),eltype(A),size(A,1))))
    calls = Ref(0)
    op = v -> (calls[] += 1; A*v)
    t = @elapsed D,V,info = eigsolve(op,x,k,which,LockedLanczos(krylovdim=m,
        maxiter=maxiter,tol=tol,tol_lock=tol_lock,verbosity=0))
    W = hcat(V...)
    actual = [norm(A*v-d*v) for (d,v) in zip(D,V)]
    rex = maximum(norm(A*V[i]-D[i]*V[i]-info.residual[i]) for i in eachindex(D))
    exact = eigvals(Hermitian(Matrix(A)))
    by, rev = KrylovKit.eigsort(which)
    sort!(exact;by=by,rev=rev)
    err = length(D)<=length(exact) ? maximum(abs.(D-exact[1:length(D)])) : Inf
    prefix = count(<=(tol),actual)
    row=Dict("case"=>name,"requested"=>k,"m"=>m,"selector"=>string(which),
      "tol"=>tol,"tol_lock"=>tol_lock,"returned"=>length(D),"converged"=>info.converged,
      "true_prefix"=>prefix,"actual_residual_max"=>maximum(actual),
      "residual_vector_error_max"=>rex,"orthogonality"=>norm(W'*W-I),
      "energy_error"=>err,"numops"=>info.numops,"calls"=>calls[],
      "numiter"=>info.numiter,"seconds"=>t,"values"=>D,"actual_residuals"=>actual)
    push!(results,row)
    open(joinpath(@__DIR__,"results.toml"),"w") do io
        TOML.print(io,Dict("cases"=>results);sorted=true)
    end
    println(name," conv=",info.converged,"/",k," residual=",maximum(actual),
      " orth=",row["orthogonality"]," error=",err," calls=",calls[]);flush(stdout)
    @testset "$name" begin
        @test info.numops == calls[]
        @test info.converged == prefix
        @test rex <= 1e-13 * max(1,norm(A))
        @test info.normres ≈ actual rtol=1e-12 atol=eps()*max(1,norm(A))
        @test row["orthogonality"] < 1e-10
        if success
            @test info.converged >= min(k,length(exact))
            @test maximum(actual) <= tol
        end
        if energy
            @test err < max(100tol,1e-9)
        end
    end
    return D,V,info
end

@testset "LockedLanczos repair" begin
    d=collect(1.0:64.0)
    Q=Matrix(qr(randn(MersenneTwister(92),64,64)).Q)
    C=Matrix(qr(randn(MersenneTwister(93),ComplexF64,64,64)).Q)
    for (label,A) in [("diagonal",Diagonal(d)),("rotated",Q*Diagonal(d)*Q'),
                     ("complex",C*Diagonal(d)*C')]
        run_case(label*"_positive",A)
        run_case(label*"_negative",A-1000I)
        run_case(label*"_positive_shift",A+1000I)
        run_case(label*"_LR",A;which=:LR)
        run_case(label*"_LM",A-30.25I;which=:LM)
    end
    clustered=vcat(collect(1:16).*1e-5,collect(1.0:48.0))
    run_case("clustered",Q*Diagonal(clustered)*Q';m=32,k=40,tol=1e-9,maxiter=2000)
    for n in (2,3,8,16)
        run_case("full_$n",Diagonal(collect(1.0:n));m=n,k=n)
        run_case("overrequested_$n",Diagonal(collect(1.0:n));m=n+2,k=n+2)
    end
    run_case("full_with_lock",Diagonal(collect(1.0:32));m=8,k=32)
    A=[0.0 1 0 0;1 0 .6 0;0 .6 2 1;0 0 1 3]
    run_case("bounds_witness",A;x=[1.0,0,0,0],k=3,m=2,tol=.5,tol_lock=.5,
             success=false,energy=false)
    run_case("loose_lock_rotated",Q*Diagonal(d)*Q';tol=1e-5,tol_lock=1e-5,
             success=false,energy=false)
    run_case("maxiter_exit",Q*Diagonal(d)*Q';maxiter=1,success=false,energy=false)
end
