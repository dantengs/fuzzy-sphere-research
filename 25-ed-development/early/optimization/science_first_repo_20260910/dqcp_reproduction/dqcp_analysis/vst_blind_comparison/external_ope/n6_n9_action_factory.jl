"""Microscopic, cache-backed action factory for N=6--9 external OPEs.

This file is included inside `N6N9CachedScientificAdapter`.  It consumes only
hash-bound cache states and fixed microscopic SO(5) definitions.  Bootstrap
numbers and continuum targets are neither inputs nor state selectors.
"""

include(joinpath(@__DIR__, "charged_fg_contractions.jl"))
using .ChargedFGContractions

const N6N9_FACTORY_SOURCE = @__FILE__
const N6N9_MODEL = "so5_dqcp_sp4_half_filled"

function n6n9_sum_observables(coefficients, observables)
    length(coefficients)==length(observables) || error("observable coefficient count")
    out=coefficients[1]*observables[1]
    for i in 2:length(observables); out += coefficients[i]*observables[i]; end
    StoreComps(out)
end

function n6n9_vector_and_tensor_observables(nm)
    vector_density=[GetDensityObs(nm,NF_DQCP,matrix) for matrix in SO5_GAMMAS]
    gamma_plus=real.((SO5_GAMMAS[4]-im*SO5_GAMMAS[3])/sqrt(2))
    density_plus=GetDensityObs(nm,NF_DQCP,gamma_plus)
    density_zero=vector_density[2]
    q23=(density_zero'*vector_density[3]+vector_density[3]'*density_zero)/2
    q24=(density_zero'*vector_density[4]+vector_density[4]'*density_zero)/2
    tensor_f=StoreComps(q24-im*q23)
    tensor_g=n6n9_sum_observables((-1.0,4.0,-1.0,-1.0,-1.0)./sqrt(20),
        Any[x'*x for x in vector_density])
    (density_zero=density_zero,density_plus=density_plus,tensor_f=tensor_f,tensor_g=tensor_g)
end

function n6n9_singlet_candidates(spec)
    FuzzifiED.ObsNormRadSq=spec.nm
    density=GetDensityObs(spec.nm,spec.nf)
    pairing=GetPairingObs(spec.nm,spec.nf,spec.omega;mom_incr=false)
    (names=["density_squared","symplectic_pair_squared"],
     observables=Any[StoreComps(density'*density),StoreComps(pairing'*pairing)])
end

function n6n9_tensor_matrices()
    q(i,j)=begin m=zeros(ComplexF64,5,5);m[i,j]=m[j,i]=inv(sqrt(2));m end
    f=(q(2,4)-im*q(2,3))/sqrt(2)
    g=Matrix(Diagonal(ComplexF64[-1,4,-1,-1,-1]./sqrt(20)))
    (fgf_trace=real(tr(f'*g*f)),ggg_trace=real(tr(g^3)))
end

function n6n9_basis(payload)
    nm=Int(getproperty(payload,:nm)); labels=collect(payload_labels(payload))
    basis=if length(labels)==5
        Basis(Confs(4nm,[2nm,0,0,0],dqcp_qnd(nm)),labels,dqcp_qnf(nm))
    elseif length(labels)==3
        Basis(Confs(4nm,[2nm,0,1,1],dqcp_qnd(nm)),labels,dqcp_qnf(nm)[[1,4,5]])
    else
        error("unrecognized cached sector-label arity $(length(labels))")
    end
    basis.dim==getproperty(payload,:basis_dim) || error("rebuilt basis/cache dimension mismatch")
    basis
end

function n6n9_term_hash(source_sha,definition,source_labels,target_labels)
    bytes2hex(SHA.sha256(join((source_sha,definition,join(source_labels,','),join(target_labels,',')),"|")))
end

function n6n9_actions(m,caches,roles)
    nm=Int(m["nm"]); v0=Float64(m["v0"]); spec=dqcp_model_spec(nm,1.0,v0)
    microscopic=n6n9_vector_and_tensor_observables(nm)
    singlet=n6n9_singlet_candidates(spec)
    legacy=dqcp_local_generator_candidates(spec;include_gradient=false)
    b0=n6n9_basis(caches["zero_pair01"].payload)
    bg=b0
    bf=n6n9_basis(caches["F_source"].payload)
    bv=n6n9_basis(caches["V_source"].payload)
    b0.dim==length(roles["vacuum"].state)==length(roles["S"].state)==length(roles["stress"].state) || error("zero role basis dispatch")
    bg.dim==length(roles["T_G"].state) && bf.dim==length(roles["T_F"].state) && bv.dim==length(roles["V"].state) || error("charged role basis dispatch")
    abs(roles["T_G"].energy-roles["T_F"].energy)<=1e-8 || error("SO(5) F/G tensor energy tie failed")
    b00_terms=[SimplifyTerms(GetComponent(x,0.0,0.0)) for x in singlet.observables]
    b20_terms=[SimplifyTerms(GetComponent(x,2.0,0.0)) for x in singlet.observables]
    b00=[Operator(b0,x) for x in b00_terms]
    b20=[Operator(b0,x) for x in b20_terms]
    diagonal=Dict("zero"=>[Operator(b0,x) for x in b00_terms],
                    "F"=>[Operator(bf,x) for x in b00_terms],
                    "G"=>[Operator(b0,x) for x in b00_terms])
    fterms=SimplifyTerms(GetComponent(microscopic.tensor_f,0.0,0.0))
    fdterms=SimplifyTerms(GetComponent(microscopic.tensor_f',0.0,0.0))
    gterms=SimplifyTerms(GetComponent(microscopic.tensor_g,0.0,0.0))
    vterms=SimplifyTerms(GetComponent(microscopic.density_plus,0.0,0.0))
    vdterms=SimplifyTerms(GetComponent(microscopic.density_plus',0.0,0.0))
    nzero=SimplifyTerms(GetComponent(microscopic.density_zero,0.0,0.0))
    fforward=Operator(b0,bf,fterms;red_q=0); fbackward=Operator(bf,b0,fdterms;red_q=0)
    gforward=Operator(b0,gterms); gbackward=Operator(b0,gterms)
    g0=gforward; gg=gforward
    g_f=Operator(bf,gterms)
    v0_to_v=Operator(b0,bv,vterms;red_q=0); vv_to_0=Operator(bv,b0,vdterms;red_q=0)
    tensor_to_v=Operator(bf,bv,nzero;red_q=1); v_to_tensor=Operator(bv,bf,nzero;red_q=1)
    den=affine_operator_match(legacy.integrals[1],GetDenIntTerms(nm,4,[1.0]),b0;num_th=1,seed=20260901+nm)
    # Match the local pair candidate to a unit-strength reference, then apply
    # the physical v0 exactly once below.  Putting v0 in both places silently
    # changes the Hamiltonian coefficient by an additional factor of v0.
    pair=affine_operator_match(legacy.integrals[2],GetPairIntTerms(nm,4,[1.0],spec.omega),b0;num_th=1,seed=20260921+nm)
    max(den.relative_residual,pair.relative_residual)<=1e-8 || error("N6--N9 local DQCP integral matching failed: density=$(den.relative_residual), pair=$(pair.relative_residual)")
    raw_h=[spec.u0*den.scale,spec.v0*pair.scale]
    source_sha=sha(N6N9_FACTORY_SOURCE)
    l0=payload_labels(caches["zero_pair01"].payload); lf=payload_labels(caches["F_source"].payload)
    lg=l0; lv=payload_labels(caches["V_source"].payload)
    hashes=Dict(
        "B00_1"=>n6n9_term_hash(source_sha,"density_squared:L0",l0,l0),
        "B00_2"=>n6n9_term_hash(source_sha,"symplectic_pair_squared:L0",l0,l0),
        "B20_1"=>n6n9_term_hash(source_sha,"density_squared:L2",l0,l0),
        "B20_2"=>n6n9_term_hash(source_sha,"symplectic_pair_squared:L2",l0,l0),
        "F"=>n6n9_term_hash(source_sha,"tensor_f:L0",l0,lf),
        "Fdagger"=>n6n9_term_hash(source_sha,"tensor_f_adjoint:L0",lf,l0),
        "G"=>n6n9_term_hash(source_sha,"tensor_g:L0",l0,lg),
        "V"=>n6n9_term_hash(source_sha,"density_plus:L0",l0,lv),
        "VVT"=>n6n9_term_hash(source_sha,"density_zero:L0:red_q=1",lf,lv),
        "FGF"=>n6n9_term_hash(source_sha,"tensor_g_on_tensor_f_sector:L0",lf,lf),
        "GGG"=>n6n9_term_hash(source_sha,"tensor_g:L0",lg,lg),
    )
    (source_sha=source_sha,candidate_names=singlet.names,b0=b0,bg=bg,bf=bf,bv=bv,
     b00=b00,b20=b20,diagonal=diagonal,fforward=fforward,fbackward=fbackward,
     gforward=gforward,gbackward=gbackward,g0=g0,gg=gg,g_f=g_f,v0_to_v=v0_to_v,
     vv_to_0=vv_to_0,tensor_to_v=tensor_to_v,v_to_tensor=v_to_tensor,
     raw_h_coefficients=raw_h,term_hashes=hashes)
end

function n6n9_rescaling_error(response,actions,vacuum)
    base=isolate_primary_singlet(response); scale=[0.7,1.3]
    replay=CandidateResponse(response.candidate_names,response.stress_amplitudes.*scale,
        response.singlet_amplitudes.*scale,response.action_norms.*abs.(scale),
        response.hamiltonian_stress_amplitude,0.0)
    alt=isolate_primary_singlet(replay)
    lhs=sum((base.coefficients[i].*(actions.b00[i]*vacuum.state) for i in 1:2);init=zeros(ComplexF64,length(vacuum.state)))
    rhs=sum((alt.coefficients[i]*scale[i].*(actions.b00[i]*vacuum.state) for i in 1:2);init=zeros(ComplexF64,length(vacuum.state)))
    norm(lhs-rhs)/max(norm(lhs),eps(Float64))
end

function n6n9_candidate_response(actions,roles)
    vacuum=roles["vacuum"]; singlet=roles["S"]; stress=roles["stress"]
    s=ComplexF64[dot(singlet.state,x*vacuum.state) for x in actions.b00]
    t=ComplexF64[dot(stress.state,x*vacuum.state) for x in actions.b20]
    norms=[hypot(norm(actions.b00[i]*vacuum.state),norm(actions.b20[i]*vacuum.state)) for i in 1:2]
    h=sum(actions.raw_h_coefficients[i]*t[i] for i in 1:2)
    raw=CandidateResponse(actions.candidate_names,t,s,norms,h,0.0)
    CandidateResponse(raw.candidate_names,raw.stress_amplitudes,raw.singlet_amplitudes,
        raw.action_norms,raw.hamiltonian_stress_amplitude,n6n9_rescaling_error(raw,actions,vacuum))
end

function n6n9_rephase(leg,phase)
    abs(abs(phase)-1)<=1e-10 || error("non-unit external-leg rephasing")
    ProjectedLeg(leg.id,leg.sector_id,leg.raw_state_ids,phase.*leg.coefficients,
        phase.*leg.state,leg.cache_sha256,leg.basis_hash,leg.k2,leg.energy,leg.energy_variance)
end

function n6n9_canonicalize(roles,actions)
    out=copy(roles); vacuum=out["vacuum"]
    av=dot(out["V"].state,actions.v0_to_v*vacuum.state); abs(av)>1e-14 || error("V phase pivot vanished")
    out["V"]=n6n9_rephase(out["V"],av/abs(av))
    ass=dot(out["V"].state,actions.v0_to_v*out["S"].state); abs(ass)>1e-14 || error("VVS phase pivot vanished")
    out["S"]=n6n9_rephase(out["S"],conj(ass)/abs(ass))
    avt=dot(out["V"].state,actions.tensor_to_v*out["T_F"].state); abs(avt)>1e-14 || error("VVT phase pivot vanished")
    out["T_F"]=n6n9_rephase(out["T_F"],conj(avt)/abs(avt))
    zf=dot(out["T_F"].state,actions.fforward*vacuum.state)
    zg=dot(out["T_G"].state,actions.gforward*vacuum.state)
    abs(zf)>1e-14 && abs(zg)>1e-14 ||
        error("tensor phase pivot vanished: abs_zf=$(abs(zf)) abs_zg=$(abs(zg))")
    abs(abs(zf)-abs(zg))<=1e-8*max(abs(zf),abs(zg),1.0) || error("tensor component norm tie failed")
    out["T_G"]=n6n9_rephase(out["T_G"],conj(zf/zg))
    out
end

function n6n9_primary(actions,roles,response)
    isolated=isolate_primary_singlet(response)
    table(leg)=leg.id in ("vacuum","S","stress") ? actions.diagonal["zero"] : leg.id=="T_F" ? actions.diagonal["F"] : leg.id=="T_G" ? actions.diagonal["G"] : error("candidate endpoint")
    vacuum_value(i)=dot(roles["vacuum"].state,actions.diagonal["zero"][i]*roles["vacuum"].state)
    centered(leg)=begin
        value=sum(isolated.coefficients[i]*(dot(leg.state,table(leg)[i]*leg.state)-vacuum_value(i)) for i in 1:2)
        abs(imag(value))<=1e-8*max(abs(value),1.0) || error("centered phase unresolved: $(leg.id)")
        real(value)
    end
    zf=dot(roles["T_F"].state,actions.fforward*roles["vacuum"].state)
    zfb=dot(roles["vacuum"].state,actions.fbackward*roles["T_F"].state)
    zg=dot(roles["T_G"].state,actions.gforward*roles["vacuum"].state)
    zgb=dot(roles["vacuum"].state,actions.gbackward*roles["T_G"].state)
    abs(zf-conj(zfb))<=1e-8*max(abs(zf),1.0) && abs(zg-conj(zgb))<=1e-8*max(abs(zg),1.0) || error("tensor forward/backward conjugacy failed")
    matrices=n6n9_tensor_matrices()
    ttt=ttt_fg_consistency(state->actions.g_f*state,
        state->actions.gg*state,roles["T_F"],roles["T_G"],real(zf),matrices.fgf_trace,matrices.ggg_trace)
    zv=dot(roles["V"].state,actions.v0_to_v*roles["vacuum"].state)
    zvb=dot(roles["vacuum"].state,actions.vv_to_0*roles["V"].state)
    abs(zv)>1e-14 && abs(zv-conj(zvb))<=1e-8*max(abs(zv),1.0) || error("V normalization/conjugacy failed")
    vvt=sqrt(2)*dot(roles["V"].state,actions.tensor_to_v*roles["T_F"].state)/zv
    vvtb=sqrt(2)*dot(roles["T_F"].state,actions.v_to_tensor*roles["V"].state)/zvb
    abs(vvt-conj(vvtb))<=1e-8*max(abs(vvt),1.0) && abs(imag(vvt))<=1e-8*max(abs(vvt),1.0) || error("VVT conjugacy/phase failed")
    pf=dot(roles["S"].state,actions.fbackward*roles["T_F"].state)/zf
    pg=dot(roles["S"].state,actions.gbackward*roles["T_G"].state)/zg
    (isolated=isolated,sss=centered(roles["S"]),stt_f=centered(roles["T_F"]),
     stt_g=centered(roles["T_G"]),stt_perm_f=pf,stt_perm_g=pg,ttt=ttt,
     lambda_vvt=real(vvt),z_t=real(zf),matrices=matrices)
end

function n6n9_forbidden(actions,roles,max_residual)
    parity="exact particle-hole parity: V is P-, S/T are P+; odd V count has no P-even scalar"
    structural(id,map)=(id=id,value=0.0+0im,normalized_solver_residual=0.0,
        operator_term_hash=actions.term_hashes["V"],source_leg_id=map,target_leg_id=map,
        operator_map="$map; $parity")
    zg=dot(roles["T_G"].state,actions.gforward*roles["vacuum"].state)
    sst=dot(roles["S"].state,actions.g0*roles["S"].state)/zg
    [structural("lambda_VVV","V,V,V"),structural("lambda_VSS","V,S,S"),
     structural("lambda_VST","V,S,T"),structural("lambda_VTT","V,T,T"),
     (id="lambda_SST",value=sst,normalized_solver_residual=max(max_residual,eps(Float64)),
      operator_term_hash=actions.term_hashes["G"],source_leg_id="S",target_leg_id="S",
      operator_map="zero->zero tensor_g; normalized by ZT_G")]
end

function build_n6_n9_actions(m,caches,initial_roles)
    actions=n6n9_actions(m,caches,initial_roles)
    lowercase(String(m["operator_contract_sha256"]))==actions.source_sha || error("manifest/factory source hash mismatch")
    roles=n6n9_canonicalize(initial_roles,actions)
    response=n6n9_candidate_response(actions,roles)
    measured=n6n9_primary(actions,roles,response)
    max_residual=maximum(Float64(getproperty(c.payload.levels[i],:h_residual)) for c in values(caches) for i in eachindex(c.payload.levels))
    forbidden=n6n9_forbidden(actions,roles,max_residual)
    cache_rows=m["cache_files"]
    contract=CacheContract("dqcp-vst-blind-comparison/v1",N6N9_MODEL,Int(m["nm"]),
        String[x["path"] for x in cache_rows],String[x["sha256"] for x in cache_rows],
        String[x["basis_sha256"] for x in cache_rows],actions.source_sha)
    apply_for(candidate,leg)=begin
        ops=leg.id in ("vacuum","S","stress") ? actions.diagonal["zero"] : leg.id=="T_F" ? actions.diagonal["F"] : leg.id=="T_G" ? actions.diagonal["G"] : error("candidate leg dispatch")
        state->ops[candidate]*state
    end
    vacuum_for(candidate,leg)=begin
        leg.id=="vacuum" || error("one common vacuum required")
        dot(leg.state,actions.diagonal["zero"][candidate]*leg.state)
    end
    probes=((channel_id="TTT_FGF",id="FGF_trace",operator_sha256=actions.term_hashes["FGF"],cg_convention="trace_Fdagger_G_F",
             apply=state->actions.g_f*state,bra_index=1,ket_index=1,z_t=measured.z_t,trace_cg=measured.matrices.fgf_trace),
            (channel_id="TTT_GGG",id="GGG_trace",operator_sha256=actions.term_hashes["GGG"],cg_convention="trace_G_cubed",
             apply=state->actions.gg*state,bra_index=2,ket_index=2,z_t=measured.z_t,trace_cg=measured.matrices.ggg_trace))
    projection_contract=String(m["projection_contract_sha256"])
    length(projection_contract)==64 || error("invalid projection contract digest")
    max_variance=Float64(get(m,"max_energy_variance",0.1))
    checks=Dict("kk_projection"=>all(x.k2<=0.25+1e-10 && x.energy_variance<=max_variance for x in values(roles)),
        "complex_coefficients"=>all(any(x->!iszero(x),c.coefficients) for c in values(roles)),
        "state_norms"=>all(abs(norm(x.state)-1)<=1e-8 for x in values(roles)),
        "state_cutoff"=>max_residual<=5e-7,
        "component_permutations"=>abs(measured.stt_f-measured.stt_g)<=1e-8 && measured.ttt.relative_error<=1e-8)
    solver=m["solver"]
    provenance="{\"protocol_id\":\"dqcp-vst-blind-comparison/v1\",\"nm\":$(m["nm"])," *
        "\"manifest_sha256\":\"$(m["__manifest_sha256"])\",\"source_commit\":\"$(m["source_commit"])\"," *
        "\"source_tree_sha256\":\"$(m["source_tree_sha256"])\",\"operator_contract_sha256\":\"$(m["operator_contract_sha256"])\"," *
        "\"result_root\":\"$(m["result_root"])\",\"solver\":{\"nstates\":$(solver["nstates"]),\"eig_tol\":$(solver["eig_tol"]),\"ncv\":$(solver["ncv"]),\"threads\":$(solver["threads"])}," *
        "\"projection_thresholds\":[0.2,0.25,0.3],\"selection\":\"fixed SO5/spin then accepted-KK H ordinal; bootstrap sealed\"}"
    (contract=contract,vacuum=roles["vacuum"],singlet=roles["S"],stress=roles["stress"],vector=roles["V"],tensor_legs=(roles["T_F"],roles["T_G"]),
     candidate_response=response,singlet_candidate_apply_for_leg=apply_for,
     singlet_candidate_vacuum_expectation_for_leg=vacuum_for,
     candidate_l0_applies=(state->actions.b00[1]*state,state->actions.b00[2]*state),
     candidate_l2_applies=(state->actions.b20[1]*state,state->actions.b20[2]*state),
     hamiltonian_candidate_coefficients=actions.raw_h_coefficients,tensor_probe_applies=probes,
     lambda_vvt=measured.lambda_vvt,stt_permutation_values=(measured.stt_perm_f,measured.stt_perm_g),
     forbidden_values=forbidden,checks=checks,projection_contract_sha256=projection_contract,
     provenance_json=provenance)
end
