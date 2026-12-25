include("/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
using .Tcc, LinearAlgebra, Random
function parity_probes()
    rng=MersenneTwister(20261022)
    for N in (4,5), half in (false,true)
        seg=half ? Tcc.build_half_segment(N) : Tcc.build_segment_spaces(N)[1]
        maps,merr=Tcc.segment_ph_maps(seg,N)
        ss=[seg,seg];qn=half ? [2N,0,2] : [2N,0,0]
        tpl=Tcc.hamiltonian_template(N)
        cs=[Tcc.BuildCompSpace(ss,qn,2L) for L in 0:1]
        plans=[Tcc.comp_parity(c,maps,maps) for c in cs]
        for L in 0:1
            c=cs[L+1];plan=plans[L+1]
            v=randn(rng,c.dim,2);v./=norm(v)
            pv=Tcc.apply_parity(plan,v)
            inv=norm(Tcc.apply_parity(plan,pv)-v)
            H=Tcc.set_g!(Tcc.BuildCompOperator(c,tpl.template),tpl,.9)
            C=Tcc.BuildCompOperator(c,tpl.c2)
            hv=hcat([H*v[:,j] for j in axes(v,2)]...)
            hpv=hcat([H*pv[:,j] for j in axes(v,2)]...)
            cv=hcat([C*v[:,j] for j in axes(v,2)]...)
            cpv=hcat([C*pv[:,j] for j in axes(v,2)]...)
            herr=norm(hpv-Tcc.apply_parity(plan,hv))/max(1,norm(hv))
            cerr=norm(cpv-Tcc.apply_parity(plan,cv))/max(1,norm(cv))
            println("PARITY N=",N," half=",half," L=",L," dim=",c.dim," map=",merr," P2=",inv," Hcomm=",herr," Ccomm=",cerr)
            @assert max(inv,herr,cerr)<1e-10
        end
        for l in 0:1
            s=cs[1];t=cs[l+1]
            O=Tcc.BuildCompOperator(s,t,only(Tcc.gamma2_terms(N,l)),2l)
            v=randn(rng,s.dim);v./=norm(v)
            pv=vec(Tcc.apply_parity(plans[1],reshape(v,:,1)))
            ov=O*v;opv=O*pv
            residual=norm(vec(Tcc.apply_parity(plans[l+1],reshape(ov,:,1)))+(-1)^l*opv)/max(1,norm(ov))
            println("PHI_PARITY N=",N," half=",half," rank=",l," residual=",residual)
            @assert residual<1e-10
        end
    end
end
parity_probes()
