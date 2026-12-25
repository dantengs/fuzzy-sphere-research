"""Basis-safe F/G contractions used by the external-OPE adapter.

All closures are keyed by *leg id*, never by vector dimension.  This is
important because N9/N10 zero and weight11 blocks can coincidentally have
compatible-looking vectors while representing different FuzzifiED bases.
"""
module ChargedFGContractions
using LinearAlgebra
export centered, fg_phase_tie, ttt_fg_consistency, forbidden_controls_ok

function centered(apply_for_leg::Function, vacuum_expectation_for_leg::Function, beta, leg)
    applies=[apply_for_leg(i,leg) for i in eachindex(beta)]
    image=sum((beta[i].*applies[i](leg.state) for i in eachindex(beta));init=zeros(ComplexF64,length(leg.state)))
    value=dot(leg.state,image)-sum(beta[i]*vacuum_expectation_for_leg(i,leg) for i in eachindex(beta))
    abs(imag(value))<=1e-8*max(abs(value),1.0)||error("unresolved centered phase for $(leg.id)")
    real(value)
end
function fg_phase_tie(f_forward::Function,f_backward::Function,g_apply::Function,vacuum,t_f,t_g)
    af=dot(t_f.state,f_forward(vacuum.state)); ab=dot(vacuum.state,f_backward(t_f.state));
    ag=dot(t_g.state,g_apply(vacuum.state)); abs(af-conj(ab))<=1e-8*max(abs(af),1.0)||error("F conjugacy failed")
    abs(abs(af)-abs(ag))<=1e-8*max(abs(af),abs(ag),1.0)||error("F/G vacuum normalization mismatch")
    phase=conj(af/ag); abs(abs(phase)-1)<=1e-8||error("bad F/G phase")
    return (f_overlap=af,g_overlap=phase*ag,phase=phase,phase_tie_error=abs(phase*ag-af)/max(abs(af),1.0))
end
function ttt_fg_consistency(g_f_apply::Function,g_g_apply::Function,t_f,t_g,z,trace_f,trace_g)
    vf=dot(t_f.state,g_f_apply(t_f.state))/(z*trace_f); vg=dot(t_g.state,g_g_apply(t_g.state))/(z*trace_g)
    abs(imag(vf))+abs(imag(vg))<=1e-8*max(abs(vf),abs(vg),1.0)||error("TTT phase unresolved")
    err=abs(real(vf)-real(vg))/max(abs(real(vf)),abs(real(vg)),eps())
    err<=1e-8||error("TTT FGF/GGG Wigner--Eckart mismatch")
    (trace=real(vf),isometric=sqrt(27/20)*real(vf),relative_error=err)
end
function forbidden_controls_ok(rows)
    required=Set(("lambda_VVV","lambda_VSS","lambda_VST","lambda_VTT","lambda_SST"))
    Set(String(x.id) for x in rows)==required||error("forbidden control set mismatch")
    all(abs(x.value)<=max(1e-10,10*x.normalized_solver_residual) for x in rows)||error("forbidden channel nonzero")
    true
end
end
