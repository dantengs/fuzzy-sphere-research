using TOML, LinearAlgebra
include("highest.jl")
using .SO5HighestFock
const D=SO5HighestFock.D

function lower_big(v,N)
    out=Dict{UInt64,BigFloat}()
    for (s,x) in v,m in 0:N-2,f in 0:3
        t,sign=D.car(s,((true,4m+f),(false,4(m+1)+f)))
        sign==0 || (out[t]=get(out,t,big(0))+sign*sqrt(BigFloat((m+1)*(N-1-m)))*x)
    end
    out
end
function raise_big(v,N)
    out=Dict{UInt64,BigFloat}()
    for (s,x) in v,m in 0:N-2,f in 0:3
        t,sign=D.car(s,((true,4(m+1)+f),(false,4m+f)))
        sign==0 || (out[t]=get(out,t,big(0))+sign*sqrt(BigFloat((m+1)*(N-1-m)))*x)
    end
    out
end
norm_big(v)=sqrt(sum(abs2(x) for x in values(v);init=big(0)))
function difference_big(a,b,scale)
    out=copy(a)
    for (s,x) in b;out[s]=get(out,s,big(0))-scale*x;end
    norm_big(out)
end

result=build_highest_target(6;max_seconds=120.0,max_rss_bytes=4*1024^3,
                            max_live_entries=2_000_000,max_stage_entries=400_000,
                            max_candidate_entries=120_000,max_candidates_per_layer=5_000,
                            retain_partial_layer=true,purify=false)
detail=result.layers[end].ladder_failure_detail
@assert !result.complete && result.layers[end].status=="ladder_stop"
J=detail.J;index=detail.index;M=detail.M
highest=result.partial_layer[J][index]
float_components,_=materialize_multiplet(highest,6,J,Inf,typemax(Int),400_000;min_M=M)

high_raise=D.norm_sparse(D.raising(highest,6))
float_raised=D.raising(float_components[M],6)
D.add_scaled!(float_raised,float_components[M+1],-sqrt((J-M)*(J+M+1));trim=false)
float_covariance=D.norm_sparse(float_raised)

big_result=setprecision(256) do
    components=Dict{Int,Dict{UInt64,BigFloat}}(J=>Dict(s=>BigFloat(x) for (s,x) in highest))
    for mu in J:-1:M+1
        child=lower_big(components[mu],6)
        fac=sqrt(BigFloat((J+mu)*(J-mu+1)))
        components[mu-1]=Dict(s=>x/fac for (s,x) in child)
    end
    raised=raise_big(components[M],6)
    cov=difference_big(raised,components[M+1],
                       sqrt(BigFloat((J-M)*(J+M+1))))
    float_at_M=Dict(s=>BigFloat(x) for (s,x) in float_components[M])
    roundoff=difference_big(float_at_M,components[M],big(1))
    (covariance=Float64(cov),float_vs_big_component=Float64(roundoff),
     highest_raising=Float64(norm_big(raise_big(components[J],6))))
end

report=Dict("N"=>6,"failed_layer"=>4,"J"=>J,"parent_index"=>index,"M"=>M,
            "kind"=>detail.kind,"float_highest_raising"=>high_raise,
            "float_covariance"=>float_covariance,
            "big_256bit_covariance_from_same_float_highest"=>big_result.covariance,
            "big_256bit_highest_raising_from_same_float_highest"=>big_result.highest_raising,
            "float_vs_big_lowered_component"=>big_result.float_vs_big_component,
            "scope"=>"256-bit lowering starts from the SAME Float64 highest vector; it tests lowering arithmetic, not higher-precision construction")
open(joinpath(@__DIR__,"ladder_diagnostic.toml"),"w") do io
    TOML.print(io,report;sorted=true)
end
println(report)
