using FuzzySphereCore, LinearAlgebra
import O5Vector, SO5DQCP

function labelled(states,C2,H;atol=5e-7)
    V=copy(states.V);HV=apply(H,V);CV=apply(C2,V);first=1
    while first<=length(states.E)
        last=first
        while last<length(states.E) && abs(states.E[last+1]-states.E[first])<=atol
            last+=1
        end
        ids=first:last;B=view(V,:,ids);HB=view(HV,:,ids);CB=view(CV,:,ids)
        C=eigen(Hermitian(B'*CB));Q=C.vectors
        # Re-diagonalize H inside equal-Casimir blocks, preserving nearby distinct energies.
        j=1
        while j<=length(C.values)
            k=j
            while k<length(C.values) && abs(C.values[k+1]-C.values[j])<2e-5;k+=1;end
            W=view(Q,:,j:k)
            Q[:,j:k]=W*eigen(Hermitian(W'*(B'*HB)*W)).vectors
            j=k+1
        end
        V[:,ids]=B*Q;HV[:,ids]=HB*Q;CV[:,ids]=CB*Q;first=last+1
    end
    E=[real(dot(view(V,:,j),view(HV,:,j))) for j in axes(V,2)]
    labels=[real(dot(view(V,:,j),view(CV,:,j))) for j in axes(V,2)]
    defects=[norm(CV[:,j]-labels[j]*V[:,j]) for j in eachindex(labels)]
    absolute=[norm(HV[:,j]-E[j]*V[:,j]) for j in eachindex(E)]
    relative=[absolute[j]/max(norm(HV[:,j]),abs(E[j]),1) for j in eachindex(E)]
    order=sortperm(E)
    E=E[order];V=issorted(order) ? V : V[:,order]
    labels=labels[order];defects=defects[order];absolute=absolute[order];relative=relative[order]
    (;E,V,C2=labels,C2_residuals=defects,residuals=relative,
      info=merge(states.info,(absolute_residuals=absolute,)))
end
channel(s,c)=findall(i->abs(s.C2[i]-c)<2e-5 && s.C2_residuals[i]<2e-5,eachindex(s.C2))

function take_states(s,ids;info=s.info,borrow_vectors=false)
    metadata=merge(info,(absolute_residuals=s.info.absolute_residuals[ids],))
    if borrow_vectors
        return (E=s.E[ids],V=view(s.V,:,ids),residuals=s.residuals[ids],info=metadata)
    end
    StateSet(s.E[ids],s.V[:,ids],s.residuals[ids];copy_vectors=false,
             info=metadata)
end

function physical_candidates(model,source,target;parallel=Threads.nthreads()>1)
    if model=="o5"
        return O5Vector.generator_candidates(source.space,target.space)
    end
    c=SO5DQCP.generator_candidates(source.space,target.space;two_M_source=0,two_M_target=0,parallel)
    [IsometryAction(O,source.U,target.U) for O in (c.density_squared,c.pair_squared)]
end

function vector_insertion(model,source,vector;parallel=Threads.nthreads()>1)
    if model=="o5"
        return O5Vector.transition(source.space,vector.space;channel=:vector,component=1,l=0)
    end
    O=SO5DQCP.vector_tensor(source.space,vector.space,:plus;two_rank=0,
                            two_M_source=0,two_M_target=0,parallel)
    IsometryAction(O,source.U,vector.U)
end

