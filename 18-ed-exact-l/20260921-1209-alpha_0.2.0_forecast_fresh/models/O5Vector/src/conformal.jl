using FuzzySphereCore: matrix_elements, fit_coefficients, lowering_matrix,
                       k2_operator, project_small_k

export generator_candidates, resolve_quantum_numbers, singlet_conformal, singlet_ope_ratio

"""Resolve L2 and C2 within degenerate energy clusters without another ED solve."""
function resolve_quantum_numbers(states, observables; energy_atol=1e-9)
    V=copy(states.V)
    first=1
    while first<=length(states.E)
        last=first
        while last<length(states.E) && abs(states.E[last+1]-states.E[first])<=energy_atol
            last+=1
        end
        B=view(V,:,first:last)
        # Integer Casimir eigenvalues and irrational relative weight separate
        # distinct (L,C2) labels in these small blocks.
        Q=eigen(Hermitian(B'*(observables.L2*B+sqrt(2)*observables.C2*B))).vectors
        V[:,first:last]=B*Q
        first=last+1
    end
    L2=real.(diag(V'*observables.L2*V))
    C2=real.(diag(V'*observables.C2*V))
    (;E=copy(states.E),V,L2,C2)
end

"""Hermitian rank-one local densities, ordered density², symmetrized gradient, field."""
function generator_candidates(source::Space,target::Space;terms=model_terms(source.N),num_th=1)
    source.N==target.N==terms.N || throw(DimensionMismatch("orbital counts differ"))
    lap=[Laplacian(v;norm_r2=Float64(terms.N)) for v in terms.vector_obs]
    densities=(terms.density_obs'*terms.density_obs,
               (terms.vector_obs'*lap+lap'*terms.vector_obs)/2,
               terms.field_obs)
    [sparse_operator(source,target,SimplifyTerms(GetComponent(d,1,0));num_th)
     for d in densities]
end

_channel(states,L2,C2) = findall(i->abs(states.L2[i]-L2)<1e-7 &&
                                     abs(states.C2[i]-C2)<1e-7,eachindex(states.E))

function _phase_row(values)
    pivot=argmax(abs.(values))
    abs(values[pivot])<1e-14 && return complex.(values)
    values .* exp(-im*angle(values[pivot]))
end

"""
Fit and test the physical singlet Lambda_z on already solved complete small blocks.
Source is 00p and target 00m. Stress sets Δ=3 and S→∂S fixes sqrt(2ΔS).
K is the donor's strict lowering-frequency part of Lambda (no energy prefactor).
The factor 3 is used only after restricting the source to L=0 and target to L=1.
The returned projection re-diagonalizes the excitation Hamiltonian in low-K² modes.
"""
function singlet_conformal(source,target,source_states,target_states;
                           theta=(U1=0.197,h1=-0.0985),threshold=0.25,num_th=1)
    source.space.sector==Sector(0,0,0,1) || throw(ArgumentError("source must be 00p"))
    target.space.sector==Sector(0,0,0,-1) || throw(ArgumentError("target must be 00m"))
    length(source_states.E)==length(source.space) &&
    length(target_states.E)==length(target.space) ||
        throw(ArgumentError("this small-block workflow requires complete source and target spectra"))
    s=resolve_quantum_numbers(source_states,source.observables)
    t=resolve_quantum_numbers(target_states,target.observables)
    scalars=_channel(s,0,0); vectors=_channel(t,2,0); stresses=_channel(s,6,0)
    length(scalars)>=2 && !isempty(stresses) && !isempty(vectors) ||
        throw(ArgumentError("required S, stress or spin-one singlet anchor missing"))
    vacuum,singlet=scalars[1:2]
    E0=s.E[vacuum]; alpha=3/(s.E[first(stresses)]-E0)
    delta_s=alpha*(s.E[singlet]-E0)
    alpha>0 && delta_s>0 || throw(ArgumentError("nonpositive anchor gap"))
    descendant=vectors[argmin(abs.(alpha.*(t.E[vectors].-E0).-(delta_s+1)))]
    others=filter(!=(descendant),vectors)
    third=isempty(others) ? nothing :
          others[argmin(abs.(alpha.*(t.E[others].-E0).-(delta_s+3)))]
    candidates=generator_candidates(source.space,target.space;terms=source.terms,num_th)
    elements=[matrix_elements(O,s,t) for O in candidates]
    leak1=_phase_row([M[descendant,vacuum] for M in elements])
    calibration=_phase_row([M[descendant,singlet] for M in elements])
    rows=isnothing(third) ? [leak1,calibration] :
         [leak1,_phase_row([M[third,vacuum] for M in elements]),calibration]
    A=reduce(vcat,permutedims.(rows))
    b=zeros(length(rows)); b[end]=sqrt(2delta_s)
    # A numerically null candidate is unidentifiable. Scaling that column to
    # unit norm would manufacture huge coefficients from roundoff at N4.
    column_norms=[norm(c) for c in eachcol(A)]
    active=findall(>(1e-12*maximum(column_norms)),column_norms)
    isempty(active) && throw(ArgumentError("all generator anchors vanish"))
    restricted_fit=fit_coefficients(A[:,active],b;real_coefficients=true,
                                    rtol=max(size(A)...)*eps(Float64))
    coefficients=zeros(length(candidates)); coefficients[active]=restricted_fit.coefficients
    fit=(;coefficients,residual=A*coefficients-b,rank=restricted_fit.rank,
         singular_values=restricted_fit.singular_values,active_columns=active,column_norms)
    dims=alpha.*(t.E[vectors].-E0)
    bracketed=any(<(delta_s+3),dims) && any(>(delta_s+3),dims)
    fit_condition=fit.rank==0 ? Inf : fit.singular_values[1]/fit.singular_values[fit.rank]
    accepted=fit.rank==3 && length(rows)==3 && bracketed &&
             fit_condition<1e8 && norm(fit.residual)<1e-8
    lambda=sum(c*M for (c,M) in zip(fit.coefficients,elements))
    raw=sum(c*M for (c,M) in zip((1.,-theta.U1,theta.h1),elements))
    abs(raw[descendant,singlet])>1e-12 || throw(ArgumentError("raw generator calibration vanishes"))
    raw_scale=sqrt(2delta_s)/raw[descendant,singlet]
    raw .*=raw_scale
    Hsource=Diagonal(s.E[scalars].-E0)
    function project(L)
        restricted=L[vectors,scalars]
        K=lowering_matrix(restricted,t.E[vectors],s.E[scalars];atol=1e-10)
        K2=k2_operator([K];weights=[3.])
        projection=project_small_k(Hsource,K2;threshold)
        lifted=s.V[:,scalars]*projection.states.V
        (;lambda=restricted,K,K2,projection,lifted,
          vacuum_leakage=sum(abs2,L[:,vacuum]),
          calibration=abs(L[descendant,singlet]))
    end
    (;source=s,target=t,scalars,vectors,alpha,delta_s,
      anchors=(vacuum,singlet,stress=first(stresses),descendant,third),
      anchor_dimensions=dims,third_bracketed=bracketed,fit,fit_condition,fit_accepted=accepted,
      constraints=A,targets=b,candidates,elements,raw_scale,
      diagnostic_fit=project(lambda),raw=project(raw),threshold,
      complete_source=true,complete_target=true)
end

"""Finite-N microscopic singlet estimator |<phi|O|S>/<phi|O|vac>|.
The charge-raising vector component normalization cancels. O is assembled once
and may be reused for original and projected singlet states.
"""
function singlet_ope_ratio(O,vacuum,singlet,phi)
    amplitudes=phi'*(O*hcat(vacuum,singlet))
    abs(amplitudes[1])>1e-12 || throw(ArgumentError("vector normalization vanishes"))
    abs(amplitudes[2]/amplitudes[1])
end
