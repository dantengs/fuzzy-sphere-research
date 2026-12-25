using FuzzifiED, FuzzifiED.SO3lver, KrylovKit, LinearAlgebra, Random, TOML, Test
const ROOT = @__DIR__
const PUBLIC = normpath(joinpath(ROOT,"..","..","paper_2609_35960_readonly_20260930","public_FuzzifiED"))
FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true
FuzzifiED.NumThreads = 1
BLAS.set_num_threads(1)
rows = Dict{String,Any}[]
@testset "Public Ising operator" begin
    for (n,l) in ((8,0),(10,0),(10,1))
        source=read(joinpath(PUBLIC,"examples","so3lver","ising_generator.jl"),String)
        source=source[1:first(findfirst("cpsp0 =",source))-1]
        source=replace(source,"nm = 12"=>"nm = $n")
        mod=Module(gensym(:Ising))
        Base.include_string(mod,source,"public_ising_smalltest")
        space=BuildCompSpace([mod.sgsp,mod.sgsp],mod.sec_tot,2l)
        op=BuildCompOperator(space,mod.cpd_hmt,mod.sgop_hmt)
        dense=Matrix(op); exact=eigvals(Hermitian(dense))
        k=min(24,space.dim-2); m=min(12,k-1)
        x=normalize(randn(MersenneTwister(261001+n*10+l),space.dim))
        calls=Ref(0); action=v->(calls[]+=1; op*v)
        elapsed=@elapsed D,V,info=eigsolve(action,x,k,:SR,LockedLanczos(krylovdim=m,
            tol=1e-10,tol_lock=1e-13,maxiter=1000,verbosity=0))
        res=[norm(op*v-d*v) for (d,v) in zip(D,V)]
        orth=norm(hcat(V...)'*hcat(V...)-I)
        err=maximum(abs.(D-exact[1:length(D)]))
        row=Dict("N"=>n,"L"=>l,"dimension"=>space.dim,"k"=>k,"m"=>m,
            "converged"=>info.converged,"returned"=>length(D),"residual_max"=>maximum(res),
            "orthogonality"=>orth,"energy_error"=>err,"numops"=>info.numops,
            "actual_calls"=>calls[],"numiter"=>info.numiter,"seconds_including_JIT"=>elapsed)
        push!(rows,row)
        open(joinpath(ROOT,"ising_results.toml"),"w") do io
            TOML.print(io,Dict("cases"=>rows);sorted=true)
        end
        println(row);flush(stdout)
        @test info.converged>=k
        @test maximum(res)<=1e-10
        @test orth<1e-10
        @test err<1e-9
        @test info.numops==calls[]
    end
end
