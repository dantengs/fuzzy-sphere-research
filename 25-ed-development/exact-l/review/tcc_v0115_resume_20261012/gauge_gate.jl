include(joinpath(ARGS[1],"src","Tcc.jl"))
using .Tcc, LinearAlgebra, DelimitedFiles, TOML
out,ref=ARGS[2:3];BLAS.set_num_threads(16)
mat(p)=Matrix{Float64}(readdlm(p,',',Float64))
B(key)=mat(joinpath(out,"gauge_maps",key*".csv"))
records=Dict{String,Any}()
for a in 0:2,b in a:2,l in 0:2
    key="s$(a)_s$(b)_L$l";r=Tcc._checked_load(joinpath(out,"kk","projections",key*".ckpt"))
    n=length(r.source_E);bb=B(key)
    Kr=mat(joinpath(ref,key*"-K2.csv"));Kn=zeros(n,n)
    for ch in r.threshold_channels[1][2]
        ch.K2===nothing && error("incomplete K2 $key")
        isempty(ch.excluded_ids) && isempty(ch.missing_L) || error("incomplete source coverage $key")
        Kn[ch.source_ids,ch.source_ids]=ch.K2
    end
    all(isfinite,Kn) || error("nonfinite K2 $key")
    kd=norm(Kn-bb'*Kr*bb)/max(1,norm(Kr));kd<=1e-6 || error("gauge K2 mismatch $key $kd")
    rec=Dict{String,Any}("relative_K2_difference"=>kd)
    Er=vec(mat(joinpath(ref,key*"-E.csv")))
    for (t,chs) in r.threshold_channels
        Pr=mat(joinpath(ref,key*"-t$t-P.csv"));Pn=zeros(n,n)
        for ch in chs
            ch.Q===nothing && error("incomplete projector $key")
            Pn[ch.source_ids,ch.source_ids]=ch.Q*ch.Q'
        end
        pd=norm(Pn-bb'*Pr*bb)
        oldmix=(I-Pr)*Diagonal(Er)*Pr;newmix=(I-Pn)*Diagonal(r.source_E)*Pn
        hd=norm(newmix-bb'*oldmix*bb)
        pd<=1e-5 && hd<=1e-5 || error("gauge projector/H mixing mismatch $key t$t $pd $hd")
        rec["projector_difference_t$t"]=pd;rec["Hmix_operator_difference_t$t"]=hd
    end
    records[key]=rec
    println("GAUGE_KK_PASS $key");flush(stdout)
end
ope=Dict{String,Any}()
for (rank,li,lf) in ((0,0,0),(2,0,2))
    key="g2_r$(rank)_L$(li)_to_L$(lf)"
    r=Tcc._checked_load(joinpath(out,"ope","edges",key*".ckpt"))
    Mr=mat(joinpath(ref,key*".csv"));Bs=B("s0_s0_L$li");Bt=B("s0_s0_L$lf")
    expected=Bt'*Mr*Bs;d=norm(r.overlaps[1]-expected)/max(1,norm(Mr))
    all(isfinite,r.overlaps[1]) && d<=1e-7 || error("signed Gamma matrix mismatch $key $d")
    ope[key]=Dict("relative_signed_matrix_difference"=>d,"entries"=>length(Mr))
    println("GAUGE_OPE_PASS $key");flush(stdout)
end
open(io->TOML.print(io,Dict("status"=>"PASS","KK"=>records,"OPE"=>ope)),joinpath(out,"gauge_comparison_3270.toml"),"w")
println("GAUGE_ALL_PASS")
