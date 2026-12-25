using TOML, LinearAlgebra
include("highest.jl")
using .SO5HighestFock
const D=SO5HighestFock.D

setprecision(256) do
    factorial_float(n)=BigFloat(factorial(big(n)))
    function cg_precise(j1,m1,j2,m2,J,M)
        m1+m2==M || return big(0)
        (abs(m1)>j1 || abs(m2)>j2 || abs(M)>J || J>j1+j2 || J<abs(j1-j2) ||
         isodd(j1+j2+J)) && return big(0)
        a=(j1+j2-J)÷2;b=(j1-j2+J)÷2;c=(-j1+j2+J)÷2
        zb=(j1-m1)÷2;zc=(j2+m2)÷2
        zd=(J-j2+m1)÷2;ze=(J-j1-m2)÷2
        triangle=factorial_float(a)*factorial_float(b)*factorial_float(c)/
                 factorial_float((j1+j2+J)÷2+1)
        numer=prod(factorial_float(k÷2) for k in
                   (j1+m1,j1-m1,j2+m2,j2-m2,J+M,J-M))
        series=sum((isodd(z) ? -big(1) : big(1))/
                   (factorial_float(z)*factorial_float(a-z)*factorial_float(zb-z)*
                    factorial_float(zc-z)*factorial_float(zd+z)*factorial_float(ze+z))
                   for z in max(0,-zd,-ze):min(a,zb,zc);init=big(0))
        sqrt(BigFloat(J+1)*triangle*numer)*series
    end

    result=build_highest_target(6;max_seconds=120.0,max_rss_bytes=4*1024^3,
                                max_live_entries=2_000_000,max_stage_entries=400_000,
                                max_candidate_entries=120_000,max_candidates_per_layer=5_000,
                                retain_partial_layer=true,purify=false)
    @assert !result.complete && result.layers[end].status=="ladder_stop"
    J=1;parent_index=10;ell=3;K=2 # first accepted p4 L+ drift >1e-10
    source=result.partial_source_layer[J][parent_index]
    allowed=[1,3,5]
    reachable=SO5HighestFock.P.reachable_angular_momenta(6,2,allowed)
    min_M=SO5HighestFock.minimum_needed_M(J,3,6,allowed,reachable)
    A,_=materialize_multiplet(source,6,J,Inf,typemax(Int),400_000;min_M)
    B=D.pair_multiplet(6,ell)
    original,_=SO5HighestFock.couple_highest(A,J,B,ell,K,Inf,typemax(Int),120_000)
    precise=D.VectorF();max_cg_delta=0.0
    for ma in -J:J
        mb=K-ma;abs(mb)>ell && continue
        old=D.cg(2J,2ma,2ell,2mb,2K,2K)
        new=Float64(cg_precise(2J,2ma,2ell,2mb,2K,2K))
        max_cg_delta=max(max_cg_delta,abs(old-new))
        abs(new)<1e-14 && continue
        for (a,x) in A[ma],(b,y) in B[mb]
            s,sign=D.wedge(a,b)
            sign==0 || (precise[s]=get(precise,s,0.0)+sign*new*x*y)
        end
    end
    D.prune!(precise;tol=1e-14)
    delta=copy(precise);D.add_scaled!(delta,original,-1.0;trim=false)
    report=Dict("layer"=>4,"source_J"=>J,"parent_index"=>parent_index,
                "ell"=>ell,"target_K"=>K,"max_coupling_CG_float_vs_256bit"=>max_cg_delta,
                "raw_Lplus_original"=>SO5HighestFock.raising_ratio(original,6),
                "raw_Lplus_precise_CG"=>SO5HighestFock.raising_ratio(precise,6),
                "candidate_Fock_difference_norm"=>D.norm_sparse(delta),
                "scope"=>"Recomputed only parent-pair coupling CG at 256 bits; parent and pair Fock inputs remain Float64")
    open(joinpath(@__DIR__,"cg_diagnostic.toml"),"w") do io
        TOML.print(io,report;sorted=true)
    end
    println(report)
end
