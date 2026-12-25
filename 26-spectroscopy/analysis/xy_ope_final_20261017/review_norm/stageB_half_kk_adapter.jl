# Pure adapter around verified frozen Tcc v0.2.7 APIs.
# Include after Tcc.jl, or from the existing follow-up job frontend.
# This file does not submit a job, solve spectra, or modify checkpoints.
# It supplies the actual half-sector KK action missing from run_kk_stage.
using LinearAlgebra

"""
half_kk_adapter(seg, windows, fit, lib, N; source_cut, ...)

windows[L] must contain E,V,C2,dim,max_h,frontier,sha. Every frontier must
already be established by a complete lowest-window/complement check, not
set to Inf merely because a fixed-nev eigensolve finished.
source_cut is a raw source-basis energy ceiling, separate from the final
projected-state Delta cuts. Its choice must be recorded as a new profile.
fit is the exact integer-run kk/calibration.ckpt payload (not ope3 beta).
Required windows are L=0:5 for projected sources L=0:4.
"""
function half_kk_adapter(seg, windows, fit, lib, N;
                         source_cut::Float64, threshold=0.25,
                         workers=Threads.nthreads(), chunk=1, cache="")
    all(haskey(windows,L) for L in 0:5) || error("half KK requires L0..L5")
    length(fit.coefficients)==2 || error("Expected frozen two-candidate calibration")
    ss=[seg,seg]
    cs=Dict(L=>Tcc.BuildCompSpace(ss,[2N,0,2],2L) for L in 0:5)
    terms=Tcc.kk_terms(N;cache)
    result=Dict{Int,Any}()
    for li in 0:4
        raw=windows[li]; cs[li].dim==raw.dim || error("Half source basis mismatch")
        ids=findall(<=(source_cut),raw.E)
        isempty(ids) && error("Empty requested half source window L$li")
        # Complete raw basis columns, not a component truncation of an existing Q.
        S=(E=raw.E[ids],V=raw.V[:,ids],C2=raw.C2[ids],parity=zeros(Int,length(ids)))
        edges=Any[]
        for lf in (li==0 ? [1] : [li-1,li,li+1])
            tar=windows[lf];cs[lf].dim==tar.dim || error("Half target basis mismatch")
            atol=max(1e-8,10*(raw.max_h+tar.max_h))
            maximum(S.E)<tar.frontier-atol || error("INCOMPLETE_HALF_KK_FRONTIER L$li->$lf")
            a=Tcc.edge_arrays(lib,ss,cs[li],cs[lf],terms,2,S.V,tar.V;workers,chunk)
            mask=[abs(t-s)>1e-5 for t in tar.C2,s in S.C2]
            all(norm(m.*mask)<=1e-6*max(1,norm(m)) for m in a.overlaps) || error("Half generator changes SO5 C2")
            push!(edges,(li=li,lf=lf,source_E=S.E,source_C2=S.C2,
                target_E=tar.E,target_C2=tar.C2,overlaps=a.overlaps,image_gram=a.image_gram,
                energy_atol=atol,target_frontier=tar.frontier,target_parities=[0],
                source_sha=raw.sha,target_sha=tar.sha,source_column_indices=ids,
                qn=[2N,0,2],calibration_coefficients=fit.coefficients))
        end
        chans=Tcc.kk_classify(edges,S,li,fit.coefficients;threshold)
        result[li]=(source=S,source_raw_indices=ids,channels=chans,edges=edges,
            calibration=fit,threshold=threshold,source_cut=source_cut,
            profile="new_half_KK_guarded_window_no_raw_to_KK_identity_substitution")
    end
    result
end

"""Exact action source from an existing saved KK mode; no coefficient-tail cut."""
function saved_fullQ_vectors(W,ch,keep)
    ch.Q===nothing && error("No saved projected channel")
    all(i->1<=i<=size(W.V,2),ch.source_ids) || error("KK source IDs outside window")
    Q=zeros(size(W.V,2),length(keep));Q[ch.source_ids,:]=ch.Q[:,keep]
    V=W.V*Q
    norm(V'*V-I)<=1e-6 || error("Projected basis normalization failed")
    (vectors=V,Q_full=Q,energies=ch.energies[keep],column_sha=Tcc.column_shas(V))
end
