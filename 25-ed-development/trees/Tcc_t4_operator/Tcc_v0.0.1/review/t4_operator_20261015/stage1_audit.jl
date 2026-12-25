# Post-run audit: exact same-g Tcc reference, all-state PH, and hard gates.
# julia stage1_audit.jl RESULTS_DIR REFERENCE_DIR
using Serialization, LinearAlgebra, TOML, SHA

function main()
    out=abspath(ARGS[1]); refdir=abspath(ARGS[2])
    report=TOML.parsefile(joinpath(out,"stage1_report.toml"))
    ref=TOML.parsefile(joinpath(refdir,"tcc_reference.toml"))
    state=deserialize(joinpath(out,"states.jls"))
    N=state.N; V=state.V; confs=state.confs
    ref["N"]==N && abs(ref["g"]-state.g)<1e-14 || error("Reference parameters differ")
    lookup=Dict(c=>i for (i,c) in enumerate(confs)); full=(1<<(4N))-1
    PV=zeros(size(V)); partner_flavor=[3,4,1,2]
    for (j,conf) in enumerate(confs)
        c=full; sign=1
        for p in (4N):-1:1
            iszero(conf&(1<<(p-1))) && continue
            m=div(p-1,4)+1; f=mod1(p,4)
            q=4*(N-m)+partner_flavor[f]
            sign*=(-1)^(N-m)*(f<=2 ? 1 : -1)*(-1)^count_ones(c&((1<<(q-1))-1))
            c &= ~(1<<(q-1))
        end
        PV[lookup[c],:]=sign.*V[j,:]
    end
    p=[dot(V[:,i],PV[:,i]) for i in axes(V,2)]
    pr=[norm(PV[:,i]-p[i]*V[:,i]) for i in axes(V,2)]
    physical=p.*sign(p[1])  # all selected states have L=0
    maximum(pr)<1e-7 && maximum(abs.(abs.(p).-1))<1e-7 || error("PH purity gate")
    maximum(abs.(physical-[1,1,-1,1,1]))<1e-7 || error("Unexpected physical parity")
    energy_error=maximum(abs.(state.energies-ref["energies"]))
    r=report["results"]; gates=report["gates"]
    errors=Dict("energies"=>energy_error,
        "ZT"=>abs(r["ZT"]-ref["ZT"]),
        "TTT_trace"=>abs(r["QG_lambdaTTT"]-ref["TTT_trace"]),
        "ttt4_QG"=>abs(abs(r["QG_lambda224"])-ref["ttt4_QG"]),
        "t4t4t_QG"=>abs(r["QG_lambda442"]-ref["t4t4t_QG"]))
    maximum(values(errors))<1e-7 || error("Existing Tcc reference mismatch: $errors")
    gates["state_orthogonality"]<1e-8 || error("State orthogonality")
    max(abs(gates["QG_zero_vacuum"]),abs(gates["QG_zero_S"]))/r["ZT"]<1e-7 || error("QG forbidden zero")
    maximum(gates["O_zero_relative_"*s] for s in ["vacuum","S","phi"])<1e-6 || error("O forbidden zero")
    gates["pole_terms_vs_gram_relative"]<1e-8 && gates["pole_vs_M0_relative"]<1e-6 || error("Gram consistency")
    gates["O_hermiticity"]<1e-9 && gates["QG_hermiticity"]<1e-9 || error("Hermiticity")
    residuals=[st[k] for st in values(report["states"]) for k in
        ["h_residual","l2_residual","c2_residual","so4_residual"]]
    maximum(residuals)<2e-7 || error("State residuals")
    # Rank-zero Gamma^2 density differs from n_A-n_B only by a common factor,
    # which cancels in the vvt calibration, matching ope3.jl's sqrt(5)/2 CG.
    gamma_charge=[sum(((c>>(p-1))&1)*(isodd(mod1(p,4)) ? 1 : -1) for p in 1:4N) for c in confs]
    D=V'*(gamma_charge.*V)
    abs(D[3,1])>1e-12 || error("Vanishing phi density normalization")
    vvt=sqrt(5)/2*abs(D[3,4])/abs(D[3,1])
    audit=Dict("status"=>"PASS_algebra_states_reference; finite_N_cross_insertion_discrepancy_present",
        "N"=>N,"g"=>state.g,"same_g_Tcc_absolute_errors"=>errors,
        "PH_raw_expectations"=>p,"PH_residuals"=>pr,"physical_parities_L0"=>physical,
        "labels"=>state.names,"max_state_residual"=>maximum(residuals),
        "abs_lambda224_ratio_O_over_QG"=>abs(r["O_lambda224"]/r["QG_lambda224"]),
        "lambda442_ratio_O_over_QG"=>r["O_lambda442"]/r["QG_lambda442"],
        "vvt_density_calibration"=>vvt,"O_lambda444_over_vvt"=>r["O_lambda444"]/vvt,
        "report_sha256"=>bytes2hex(sha256(read(joinpath(out,"stage1_report.toml")))),
        "audit_script_sha256"=>bytes2hex(sha256(read(@__FILE__))))
    open(io->TOML.print(io,audit;sorted=true),joinpath(out,"stage1_audit.toml"),"w")
    println(audit)
    println("STAGE1_AUDIT_PASS N=$N")
end
main()
