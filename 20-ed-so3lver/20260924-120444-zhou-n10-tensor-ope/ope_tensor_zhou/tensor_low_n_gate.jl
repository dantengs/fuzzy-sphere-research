#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true
include(get(ENV, "ZHOU_TENSOR_TERMS",
    joinpath(@__DIR__, "tensor_local_terms.jl")))
using .ZhouTensorLocalTerms
include(get(ENV, "ZHOU_HALF_PROBE",
    joinpath(@__DIR__, "reference_half_sector_probe.jl")))

sha(path) = bytes2hex(open(sha256, path))
function checked(path)
    data = joinpath(path, "payload.jls")
    sha(data) == strip(read(joinpath(path, "sha256.txt"), String)) || error("SHA mismatch: $path")
    open(deserialize, data)
end

function phase_bra(v, amp)
    abs(amp) > 1e-12 || error("zero canonical bra anchor")
    (amp/abs(amp)) .* v
end
function phase_ket(v, amp)
    abs(amp) > 1e-12 || error("zero canonical ket anchor")
    (conj(amp)/abs(amp)) .* v
end

function main(args)
    length(args) == 4 || error("usage: tensor_low_n_gate.jl N frozen-root output.csv threads")
    nm = parse(Int,args[1]); nm in (4,6) || error("N must be 4 or 6")
    root = abspath(args[2]); out = abspath(args[3]); nth = parse(Int,args[4])
    FuzzifiED.NumThreads = nth
    println("TERM_GATE_BEGIN N=$nm")
    term_errors = Dict{Symbol,Tuple}()
    for q in (:F,:Fdag,:G)
        cpd = tensor_couplings(nm,q)
        direct = direct_tensor_terms(nm,q)
        reconstructed = expanded_coupling_terms(nm,cpd)
        err, nd, nr = term_error(direct,reconstructed)
        println("TERM_GATE N=$nm q=$q error=$err direct=$nd reconstructed=$nr channels=$(length(cpd))")
        err <= 1e-11 && nd == nr || error("four-flavor/two-segment Terms mismatch N=$nm q=$q")
        term_errors[q] = (err,nd,length(cpd))
        GC.gc()
    end

    run = checked(joinpath(root,"run.ckpt"))
    run.meta.nm == nm && run.meta.g == 0.9437 || error("frozen lowN model mismatch")
    intseg = checked(joinpath(root,"segment_spaces.ckpt")).spaces[1]
    ispace = BuildCompSpace([intseg,intseg],[2nm,0,0],0)
    ikey = joinpath(root,"blocks","s0_s0_L0")
    ieig = checked(joinpath(ikey,"eig.ckpt"))
    irows = checked(joinpath(ikey,"result_h.ckpt")).rows
    size(ieig.vectors,1) == ispace.dim || error("integer basis dimension mismatch")
    pickint(c2) = first(i for i in eachindex(irows) if abs(irows[i].c2-c2)<1e-5)
    ivac, iphi, itg = pickint(0), pickint(2), pickint(5)
    ising = first(i for i in ivac+1:length(irows) if abs(irows[i].c2)<1e-5)
    vac = ieig.vectors[:,ivac]; phi = ieig.vectors[:,iphi]
    tg = ieig.vectors[:,itg]; sing = ieig.vectors[:,ising]

    hseg = build_half_segment(nm)
    hspace = BuildCompSpace([hseg,hseg],[2nm,0,2],0)
    hterms,c2terms = build_half_terms(nm)
    H = BuildCompOperator(hspace,hterms)
    C = BuildCompOperator(hspace,c2terms)
    nev = min(16,hspace.dim-2)
    ev, evec = GetEigensystem(H,nev;issymmetric=true,tol=1e-10)
    order = sortperm(real.(ev)); ev = real.(ev[order]); evec = evec[:,order]
    cvals = [dot(evec[:,i],C*evec[:,i]) for i in eachindex(ev)]
    itf = first(i for i in eachindex(ev) if abs(cvals[i]-5)<1e-5)
    tf = evec[:,itf]
    rh = norm(H*tf-ev[itf]*tf); rc = norm(C*tf-cvals[itf]*tf)
    max(rh,rc) <= 1e-7 || error("half T state residual failed")
    pf = dot(tf,PermFirstSecondSegs(hspace,tf))
    pg = dot(tg,PermFirstSecondSegs(ispace,tg))
    println("STATE_GATE N=$nm integer_dim=$(ispace.dim) half_dim=$(hspace.dim) T_F_E=$(ev[itf]) T_G_E=$(ieig.energy[itg]) H_res=$rh C_res=$rc parity_F=$pf parity_G=$pg")
    abs(ev[itf]-ieig.energy[itg]) <= 1e-8 || error("T F/G energy mismatch")
    max(abs(pf-1),abs(pg-1)) <= 1e-8 || error("T F/G exchange parity mismatch")

    qf = tensor_f_fierz_couplings(nm;radius2=Float64(nm))
    ef,_,_ = term_error(direct_tensor_terms(nm,:F;radius2=Float64(nm)),
        expanded_coupling_terms(nm,qf))
    ef <= 1e-11 || error("factorized Q_F Terms mismatch: $ef")
    qfd = tensor_fdag_fierz_couplings(nm;radius2=Float64(nm))
    efd,_,_ = term_error(direct_tensor_terms(nm,:Fdag;radius2=Float64(nm)),
        expanded_coupling_terms(nm,qfd))
    efd <= 1e-11 || error("factorized Q_F† Terms mismatch: $efd")
    qg = tensor_g_fierz_couplings(nm;radius2=Float64(nm))
    eg,_,_ = term_error(direct_tensor_terms(nm,:G;radius2=Float64(nm)),
        expanded_coupling_terms(nm,qg))
    eg <= 1e-11 || error("factorized Q_G Terms mismatch: $eg")
    F = BuildCompOperator(ispace,hspace,qf)
    Fd = BuildCompOperator(hspace,ispace,qfd)
    Gi = BuildCompOperator(ispace,qg)
    Gh = BuildCompOperator(hspace,qg)
    zfraw = dot(tf,F*vac); zfback = dot(vac,Fd*tf)
    conjugacy = abs(zfraw-conj(zfback))/max(abs(zfraw),abs(zfback),eps())
    conjugacy <= 1e-8 || error("Q_F adjoint failed: $conjugacy")
    zgraw = dot(tg,Gi*vac)
    tf = phase_bra(tf,zfraw); tg = phase_bra(tg,zgraw)
    zf = dot(tf,F*vac); zg = dot(tg,Gi*vac)
    tie = abs(zf-zg)/max(abs(zf),abs(zg),eps())
    println("PRE_Z_GATE N=$nm zfraw=$zfraw zfback=$zfback zgraw=$zgraw zf=$zf zg=$zg conj=$conjugacy tie=$tie")
    tie <= 1e-8 || error("F/G tensor normalizer tie failed: $tie")
    fdiag = dot(tf,Gh*tf); gdiag = dot(tg,Gi*tg)
    cg_f = 3/(2sqrt(20)); cg_g = 3/sqrt(20)
    trace_f = fdiag/(zf*cg_f); trace_g = gdiag/(zg*cg_g)
    spread = abs(trace_f-trace_g)/max(abs(trace_f),abs(trace_g),eps())
    println("PRE_TTT_GATE N=$nm zf=$zf zg=$zg conjugacy=$conjugacy tie=$tie fdiag=$fdiag gdiag=$gdiag trace_f=$trace_f trace_g=$trace_g spread=$spread")
    for flow in (-2,0,2)
        part = filter(c -> c.sec[1,1] == flow, qg)
        isempty(part) && continue
        op = BuildCompOperator(hspace,part)
        println("ZHOU_QG_HALF_FLOW N=$nm dNeA=$flow channels=$(length(part)) value=$(dot(tf,op*tf))")
    end
    spread <= 1e-8 || error("TTT FGF/GGG gate failed: $spread")

    den = AngModes(GetDensityObs(nm,2,Matrix{Int}(I,2,2);norm_r2=Float64(nm)))
    d0 = FilterL2(den,0)
    ncpd = SingleSegCouple(2,1,d0,0,[0,0,0]) -
           SingleSegCouple(2,2,d0,0,[0,0,0])
    Nop = BuildCompOperator(ispace,ncpd)
    phi = phase_bra(phi,dot(phi,Nop*vac))
    sing = phase_ket(sing,dot(phi,Nop*sing))
    stt_f = dot(sing,Fd*tf)/zf
    stt_g = dot(sing,Gi*tg)/zg
    stt_spread = abs(stt_f-stt_g)
    println("MATRIX_GATE N=$nm ZF=$zf ZG=$zg conjugacy=$conjugacy tie=$tie FGF=$fdiag GGG=$gdiag trace_F=$trace_f trace_G=$trace_g spread=$spread STT_F=$stt_f STT_G=$stt_g")
    isfinite(stt_spread) || error("nonfinite STT proxy")

    mkpath(dirname(out)); isfile(out) && error("refuse overwrite $out")
    temp, io = mktemp(dirname(out);cleanup=false)
    try
        println(io,"N,g,int_dim,half_dim,int_payload_sha256,Z_TF,Z_TG,QF_conjugacy_error,FG_normalizer_tie,FGF,GGG,TTT_trace_FGF,TTT_trace_GGG,TTT_trace_spread,TTT_isometric_FGF,TTT_isometric_GGG,STT_cross_F,STT_cross_G,STT_cross_spread,F_terms_error,G_terms_error,status")
        vals=(nm,0.9437,ispace.dim,hspace.dim,sha(joinpath(ikey,"eig.ckpt","payload.jls")),
              zf,zg,conjugacy,tie,fdiag,gdiag,trace_f,trace_g,spread,
              sqrt(27/20)*trace_f,sqrt(27/20)*trace_g,stt_f,stt_g,stt_spread,
              term_errors[:F][1],term_errors[:G][1],"lowN_operator_and_component_gate_pass_STT_diagnostic")
        println(io,join(vals,',')); flush(io); close(io); mv(temp,out;force=false)
    finally
        isopen(io) && close(io)
        isfile(temp) && rm(temp;force=true)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main(ARGS)
