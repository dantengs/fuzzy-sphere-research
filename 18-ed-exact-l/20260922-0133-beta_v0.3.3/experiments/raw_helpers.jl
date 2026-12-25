using FuzzySphereCore, LinearAlgebra
import SO5DQCP
# The isolated DQCP target driver does not need the O5/FuzzifiED dependency tree.
# Ordinary callers retain the original eager import unless explicitly DQCP-only.
if !isdefined(@__MODULE__,:DQCP_ONLY_E2E) || !getfield(@__MODULE__,:DQCP_ONLY_E2E)
    import O5Vector
end

function labelled(states,C2,H;atol=5e-7,parallel=Threads.nthreads()>1 && size(states.V,1)>=32768)
    V=copy(states.V);HV=apply(H,V);CV=apply(C2,V);first=1
    clusters=UnitRange{Int}[]
    while first<=length(states.E)
        last=first
        while last<length(states.E) && abs(states.E[last+1]-states.E[first])<=atol
            last+=1
        end
        push!(clusters,first:last);first=last+1
    end
    SO5DQCP.foreach_chunk(length(clusters);workers=parallel ? min(8,Threads.nthreads()) : 1,grain=1) do index
        local ids=clusters[index]
        local B=view(V,:,ids);local HB=view(HV,:,ids);local CB=view(CV,:,ids)
        local C=eigen(Hermitian(B'*CB));local Q=C.vectors
        local j=1
        while j<=length(C.values)
            local k=j
            while k<length(C.values) && abs(C.values[k+1]-C.values[j])<2e-5;k+=1;end
            local W=view(Q,:,j:k)
            Q[:,j:k]=W*eigen(Hermitian(W'*(B'*HB)*W)).vectors
            j=k+1
        end
        V[:,ids]=B*Q;HV[:,ids]=HB*Q;CV[:,ids]=CB*Q
    end
    E=zeros(length(states.E));labels=similar(E);defects=similar(E);absolute=similar(E);relative=similar(E)
    SO5DQCP.foreach_chunk(length(E);workers=parallel ? min(8,Threads.nthreads()) : 1,grain=1) do j
        E[j]=real(dot(view(V,:,j),view(HV,:,j)))
        labels[j]=real(dot(view(V,:,j),view(CV,:,j)))
        local h=0.0;local c=0.0
        for i in axes(V,1)
            h+=abs2(HV[i,j]-E[j]*V[i,j]);c+=abs2(CV[i,j]-labels[j]*V[i,j])
        end
        absolute[j]=sqrt(h);defects[j]=sqrt(c)
        relative[j]=absolute[j]/max(norm(view(HV,:,j)),abs(E[j]),1)
    end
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

