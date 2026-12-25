#!/usr/bin/env julia
# Low-N physics gate for the SO5 vector/current channel in the two-segment
# sA=sB=1/2 highest-weight space. N10 production uses a separate checkpointed
# runner after this reproduces the independent four-flavor reference.

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Printf
using SHA

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true

const DIMS = Dict(4 => (10, 22), 6 => (180, 508), 10 => (394570, 1172134),
                  11 => (3274744, 9750284))
const DENOM_R2_1 = Dict(4 => 1.385885229607208, 6 => 1.8293289114902007)
const REF_J = Dict(4 => 0.7343328726999043, 6 => 0.7504299632109654)
const REF_T = Dict(4 => 1.1014564638818614, 6 => 1.1515489286980547)

function phase_coefficient(nm)
    isodd(nm) ? -0.5 : 0.5
end

function build_half_segment(nm)
    sec_pt = stack([[ne, ((nm+1)*ne) % 2, 1] for ne in 1:2:(2nm-1)])
    qnd_pt = [GetNeQNDiag(2nm), GetLz2QNDiag(nm, 2),
              GetFlavQNDiag(nm, 2, [1,-1])]
    BuildSegSpaces(2nm, sec_pt, qnd_pt,
        GetLzLpTerms(nm,2), GetC2Terms(nm,2,:SU), [Float64[0.75]])[1]
end

function build_half_spaces(nm, seg)
    spaces = [BuildCompSpace([seg,seg], [2nm,0,2], 2ell) for ell in 0:1]
    (spaces[1].dim, spaces[2].dim) == DIMS[nm] || error(
        "half-sector dimension mismatch: $((spaces[1].dim,spaces[2].dim)) != $(DIMS[nm])")
    spaces
end

function build_half_terms(nm, g=0.9437)
    s = (nm - 1) / 2

    den = GetDensityMod(nm,2,Matrix{Int}(I,2,2))
    pair = GetPairingMod(nm,2,[0 1;0 0])
    den_terms = SingleSegCouple(2,1,GetDenIntTerms(nm,2),[0,0,0]) +
        SingleSegCouple(2,2,GetDenIntTerms(nm,2),[0,0,0]) +
        2*CoupleDecomps([den,den],ConvPsPot(RecoupleAngMom(s,[1]))...,
                        [0 0;0 0;0 0])
    pair_terms = SingleSegCouple(2,1,GetPairIntTerms(nm,2,[0 1;0 0]),[0,0,0]) +
        SingleSegCouple(2,2,GetPairIntTerms(nm,2,[0 1;0 0]),[0,0,0]) +
        CoupleDecomps([pair',pair],ConvPsPot(s,[1])...,[2 -2;0 0;0 0]) +
        CoupleDecomps([pair,pair'],ConvPsPot(s,[1])...,[-2 2;0 0;0 0])
    hterms = den_terms - g*pair_terms

    c2seg = GetC2Terms(nm,2,:SU) + 0.5*GetPolTerms(nm,2)
    c2terms = SingleSegCouple(2,1,c2seg,[0,0,0]) +
        SingleSegCouple(2,2,c2seg,[0,0,0]) +
        CoupleDecomps([den,den],ConvPsPot(Dict([2s-l=>phase_coefficient(nm)
             for l in 0:2s]))...,[0 0;0 0;0 0]) +
        CoupleDecomps([pair',pair],ConvPsPot(Dict([2s-l=>-1 for l in 0:2:2s]))...,
                       [2 -2;0 0;0 0]) +
        CoupleDecomps([pair,pair'],ConvPsPot(Dict([2s-l=>-1 for l in 0:2:2s]))...,
                       [-2 2;0 0;0 0])
    return hterms, c2terms
end

function model(nm)
    seg = build_half_segment(nm)
    spaces = build_half_spaces(nm, seg)
    hterms, c2terms = build_half_terms(nm)
    return seg, spaces, hterms, c2terms
end

function states(nm, spaces, seg, hterms, c2terms, nstates)
    sg_h = BuildSegOperators([seg,seg],hterms)
    sg_c2 = BuildSegOperators([seg,seg],c2terms)
    all = Dict{Int,Vector{NamedTuple}}()
    for ell in 0:1
        space = spaces[ell+1]
        H = BuildCompOperator(space,hterms,sg_h)
        C = BuildCompOperator(space,c2terms,sg_c2)
        nev = min(nstates, space.dim-2)
        energy, vectors = GetEigensystem(H,nev; issymmetric=true,tol=1e-10)
        rows = NamedTuple[]
        for i in eachindex(energy)
            v = Vector{Float64}(vectors[:,i])
            cv = C*v
            c2 = dot(v,cv)
            rh = norm(H*v-energy[i]*v)
            rc = norm(cv-c2*v)
            rh <= 1e-6 && rc <= 1e-6 || error(
                "half-sector eigenstate gate failed N,L,i=$((nm,ell,i)) H=$rh C2=$rc")
            push!(rows,(energy=Float64(energy[i]),c2=c2,rh=rh,rc=rc,
                        norm=norm(v),state=v,original_index=i))
        end
        sort!(rows;by=r->r.energy)
        all[ell]=rows
        println("EIG N=$nm L=$ell D=$(space.dim) count=$(length(rows)) maxH=$(maximum(r.rh for r in rows)) maxC2=$(maximum(r.rc for r in rows))")
    end
    return all
end

function pick(rows,c2,label)
    found = filter(r->abs(r.c2-c2)<1e-4,rows)
    isempty(found) && error("missing $label C2=$c2")
    first(found)
end

function main(args)
    length(args)==3 || error("usage: half_sector_probe.jl N threads output.csv")
    nm=parse(Int,args[1]); nth=parse(Int,args[2]); out=abspath(args[3])
    nm in (4,6) || error("N4/N6 physics gate only")
    FuzzifiED.NumThreads=nth
    println("BUILD N=$nm highest_weight=(1,1) sA=sB=1/2")
    seg,spaces,hterms,c2terms=model(nm)
    labels=states(nm,spaces,seg,hterms,c2terms,32)
    phi=pick(labels[0],2,"phi11")
    tensor=pick(labels[0],5,"T11")
    current=pick(labels[1],3,"J11")
    obs=AngModes(GetDensityObs(nm,2,Matrix{Int}(I,2,2);norm_r2=1.0))
    q=[0,0,0]
    cpd0=SingleSegCouple(2,1,FilterL2(obs,0),0,q)-
         SingleSegCouple(2,2,FilterL2(obs,0),0,q)
    cpd1=SingleSegCouple(2,1,FilterL2(obs,1),2,q)-
         SingleSegCouple(2,2,FilterL2(obs,1),2,q)
    m0=BuildCompOperator(spaces[1],cpd0)
    m1=BuildCompOperator(spaces[1],spaces[2],cpd1,2)
    amp_t=dot(phi.state,m0*tensor.state)
    amp_j=dot(current.state,m1*phi.state)
    norm_ref=DENOM_R2_1[nm]
    f_t=sqrt(2)*abs(amp_t)/norm_ref
    f_j=sqrt(3)*abs(amp_j)/norm_ref
    abs(f_t-REF_T[nm])<=1e-7 || error("T11 OPE reference gate failed: $f_t vs $(REF_T[nm])")
    abs(f_j-REF_J[nm])<=1e-7 || error("J11 OPE reference gate failed: $f_j vs $(REF_J[nm])")
    mkpath(dirname(out))
    open(out,"w") do io
        println(io,"N,g,segment_spin,source_weight,phi_energy,phi_C2,current_energy,current_C2,tensor_energy,tensor_C2,dim_L0,dim_L1,amp_phi_to_J_rank1,amp_T_to_phi_rank0,density_normalization_R2_1,f_phi_phi_J,f_phi_phi_T,legacy_J,legacy_T,maximum_H_residual,maximum_C2_residual,status")
        vals=(nm,0.9437,0.5,"11",phi.energy,phi.c2,current.energy,current.c2,
              tensor.energy,tensor.c2,spaces[1].dim,spaces[2].dim,amp_j,amp_t,
              norm_ref,f_j,f_t,REF_J[nm],REF_T[nm],
              maximum(r.rh for rr in values(labels) for r in rr),
              maximum(r.rc for rr in values(labels) for r in rr),"validated_lowN")
        println(io,join(vals,','))
    end
    @printf("GATE_PASS N=%d fJ=%.16g fT=%.16g output=%s\n",nm,f_j,f_t,out)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main(ARGS)
