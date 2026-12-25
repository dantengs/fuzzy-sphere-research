# Full local coefficients and factorized remaining roots; no global SO5 kernel or H.
using LinearAlgebra, Serialization, TOML, SHA, Random, Dates
include(joinpath(@__DIR__,"local_coefficients_robust.jl"))
include(joinpath(@__DIR__,"../N10_group_theory_20260921/structured_characters.jl"))
const SC=StructuredCharacters
const P=SC.P
function memory()
    Dict(split(line)[1]=>parse(Int,split(line)[2]) for line in eachline("/proc/self/status")
         if startswith(line,"VmRSS:") || startswith(line,"VmHWM:"))
end
function record(path,data)
    open(path,"w") do io;TOML.print(io,data;sorted=true);end
end
function stage(name)
    println((stage=name,at=string(now()),memory=memory()));flush(stdout)
end
function one_character(out,t,q,payload,N,L,rep,C,X)
    BLAS.set_num_threads(parse(Int,get(ENV,"GROUP_BLAS_THREADS","4")))
    started=time();b=SC.build_characters(t,q.Q,payload.source;L,C,X)
    tc=0;tx=0;tcx=0
    for i in eachindex(b.owner)
        b.Cperm[i]==i && (tc+=b.Csign[i])
        b.Xperm[i]==i && (tx+=b.Xsign[i])
        b.Cperm[b.Xperm[i]]==i && (tcx+=b.Xsign[i]*b.Csign[b.Xperm[i]])
    end
    numerator=length(b.owner)+C*tc+X*tx+C*X*tcx
    numerator%4==0 && numerator÷4==b.dim || error("Burnside dimension mismatch")
    if rep==:singlet
        expected=N==11 ? Dict(0=>322628,1=>948840,2=>1561374)[L] : Dict(0=>2712406,1=>8044632,2=>13269989)[L]
        b.dim==expected || error("Independent branching/C/X count mismatch: N=$N L=$L got=$(b.dim) want=$expected")
    end
    rng=MersenneTwister(20260922);x=randn(rng,b.dim);x/=norm(x)
    y=zeros(length(b.owner));back=similar(x);z=similar(y)
    SC.lift!(y,b,x);SC.restrict!(back,b,y)
    err=norm(back-x);cr=norm(SC.apply_generator!(z,b,y,:C)-C*y);xr=norm(SC.apply_generator!(z,b,y,:X)-X*y)
    maximum((err,cr,xr))<2e-8 || error("Structured character action validation failed")
    merge!(b.report,Dict("representation"=>string(rep),"roundtrip_residual"=>err,
        "C_character_residual"=>cr,"X_character_residual"=>xr,"integer_C_trace"=>tc,
        "integer_X_trace"=>tx,"integer_CX_trace"=>tcx,"Burnside_dimension_exact"=>true,
        "independent_branching_dimension_checked"=>rep==:singlet,
        "seconds_including_action_validation"=>time()-started,"memory"=>memory()))
    name="$(rep)_L$(L)"
    serialize(joinpath(out,"characters_$name.jls"),b)
    record(joinpath(out,"characters_$name.toml"),b.report)
    b.report
end
function main(N,out)
    N in (11,12) || error("N11/N12 only")
    mkpath(out);began=time();cd=joinpath(out,"coefficients");fd=joinpath(out,"root_factors");chd=joinpath(out,"characters")
    mkpath(fd);mkpath(chd)
    summary=Dict{String,Any}("N"=>N,"scope"=>"local SU2 coefficients, factorized SO5 roots and structured C/X intermediate; no full SO5 kernel, H or eigenproblem",
        "Hamiltonian_constructed"=>false,"full_SO5_basis_constructed"=>false,"julia_threads"=>Threads.nthreads(),
        "started_at"=>string(now()),"coefficient_source_sha256"=>bytes2hex(open(sha256,joinpath(@__DIR__,"local_coefficients_robust.jl"))),
        "factor_source_sha256"=>bytes2hex(open(sha256,joinpath(@__DIR__,"../N10_group_theory_20260921/basis_probe.jl"))),
        "character_source_sha256"=>bytes2hex(open(sha256,joinpath(@__DIR__,"../N10_group_theory_20260921/structured_characters.jl"))))
    record(joinpath(out,"foundation_summary.toml"),summary)
    stage("local_coefficients_start");local_coefficients(cd,N);stage("local_coefficients_done")
    q=deserialize(joinpath(cd,"coefficients.jls"));t=deserialize(joinpath(cd,"tower.jls"))
    q.N==t.N==N || error("N mismatch")
    summary["coefficients"]=TOML.parsefile(joinpath(cd,"report.toml"));delete!(summary["coefficients"],"blocks")
    record(joinpath(out,"foundation_summary.toml"),summary)
    for (L,rep,C,X) in ((0,:singlet,1,1),(1,:singlet,-1,1),(2,:singlet,1,1),(0,:vector,-1,-1))
        name="$(rep)_L$(L)";stage("factors_"*name*"_start")
        summary["factors_"*name]=P.run_coefficient_probe(fd,t,q.Q;N,L,representation=rep,Q_upto1=q.Q_upto1)
        record(joinpath(out,"foundation_summary.toml"),summary);stage("factors_"*name*"_done")
        payload=deserialize(joinpath(fd,"root_factors_$name.jls"));stage("characters_"*name*"_start")
        summary["characters_"*name]=one_character(chd,t,q,payload,N,L,rep,C,X)
        record(joinpath(out,"foundation_summary.toml"),summary);stage("characters_"*name*"_done")
        payload=nothing;GC.gc()
    end
    summary["completed_at"]=string(now());summary["total_seconds"]=time()-began
    summary["status"]="LOCAL_COEFFICIENTS_ROOT_FACTORS_AND_STRUCTURED_CHARACTERS_COMPLETE"
    summary["memory"]=memory();record(joinpath(out,"foundation_summary.toml"),summary)
    stage("all_requested_foundations_done")
end
main(parse(Int,ARGS[1]),ARGS[2])

