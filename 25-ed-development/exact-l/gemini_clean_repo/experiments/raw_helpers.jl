using FuzzySphereCore, LinearAlgebra
import O5Vector, SO5DQCP

function labelled(states,C2,H;atol=5e-7)
    V=copy(states.V);HV=apply(H,V);CV=apply(C2,V);first=1
    while first<=length(states.E)
        last=first
        while last<length(states.E) && abs(states.E[last+1]-states.E[first])<=atol
            last+=1
        end
        ids=first:last;B=V[:,ids];HB=HV[:,ids];CB=CV[:,ids]
        C=eigen(Hermitian(B'*CB));Q=C.vectors
        # Re-diagonalize H inside equal-Casimir blocks, preserving nearby distinct energies.
        j=1
        while j<=length(C.values)
            k=j
            while k<length(C.values) && abs(C.values[k+1]-C.values[j])<2e-5;k+=1;end
            W=Q[:,j:k]
            Q[:,j:k]=W*eigen(Hermitian(W'*(B'*HB)*W)).vectors
            j=k+1
        end
        V[:,ids]=B*Q;HV[:,ids]=HB*Q;CV[:,ids]=CB*Q;first=last+1
    end
    E=real.(diag(V'*HV));order=sortperm(E);E=E[order]
    V=V[:,order];HV=HV[:,order];CV=CV[:,order]
    labels=real.(diag(V'*CV))
    defects=[norm(CV[:,j]-labels[j]*V[:,j]) for j in eachindex(labels)]
    absolute=[norm(HV[:,j]-E[j]*V[:,j]) for j in eachindex(E)]
    relative=[absolute[j]/max(norm(HV[:,j]),abs(E[j]),1) for j in eachindex(E)]
    (;E,V,C2=labels,C2_residuals=defects,residuals=relative,
      info=merge(states.info,(absolute_residuals=absolute,)))
end
channel(s,c)=findall(i->abs(s.C2[i]-c)<2e-5 && s.C2_residuals[i]<2e-5,eachindex(s.C2))

function take_states(s,ids;info=s.info)
    StateSet(s.E[ids],s.V[:,ids],s.residuals[ids];
             info=merge(info,(absolute_residuals=s.info.absolute_residuals[ids],)))
end

"""
    sandwich(O, source, target)

Full-space operator expressed between two possibly compressed sectors. Sectors
prepared with flavour-HW compression carry the isometry `W` of their full
exact-L space; the compressed matrix element is then W_target' O W_source,
materialised (the N <= 9 route). Sectors without an isometry return `O`
unchanged, so the uncompressed pipeline path stays exactly what it was.
"""
sandwich(O,source,target) =
    (hasproperty(source,:W) && !isnothing(source.W)) ?
        target.W' * (O * source.W) : O

is_compressed_sector(sector) = hasproperty(sector,:W) && !isnothing(sector.W)

function physical_candidates(model,source,target;op_route=:stream)
    if model=="o5"
        # Compressed sectors never need the full rectangular operator: the
        # streaming route assembles it in column blocks and contracts each
        # block immediately (see O5Vector.reduced_matrix_elements).
        if op_route==:stream && is_compressed_sector(source) && is_compressed_sector(target)
            return O5Vector.generator_candidates_reduced(source.space,target.space,
                                                         source.W,target.W)
        end
        return [sandwich(O,source,target) for O in O5Vector.generator_candidates(source.space,target.space)]
    end
    c=SO5DQCP.generator_candidates(source.space,target.space;two_M_source=0,two_M_target=0)
    [IsometryAction(O,source.U,target.U) for O in (c.density_squared,c.pair_squared)]
end

function vector_insertion(model,source,vector;op_route=:stream)
    if model=="o5"
        if op_route==:stream && is_compressed_sector(source) && is_compressed_sector(vector)
            return O5Vector.transition_reduced(source.space,vector.space,source.W,vector.W;
                                               channel=:vector,component=1,l=0)
        end
        return sandwich(O5Vector.transition(source.space,vector.space;channel=:vector,component=1,l=0),
                        source,vector)
    end
    O=SO5DQCP.vector_tensor(source.space,vector.space,:plus;two_rank=0,
                            two_M_source=0,two_M_target=0)
    IsometryAction(O,source.U,vector.U)
end

