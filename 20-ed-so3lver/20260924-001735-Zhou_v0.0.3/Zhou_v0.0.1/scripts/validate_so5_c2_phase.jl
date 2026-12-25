#!/usr/bin/env julia
include(joinpath(@__DIR__, "so5_c2_density_phase.jl"))
using .SO5C2DensityPhase
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Random
using TOML

length(ARGS) == 2 || error("usage: validate_so5_c2_phase.jl N OUTPUT.toml")
nm = parse(Int, ARGS[1])
FuzzifiED.ElementType = Float64
ne = 2 * nm
s = (nm-1)/2
qnd = [GetNeQNDiag(nm*2), GetLz2QNDiag(nm,2), GetFlavQNDiag(nm,2,[1,-1])]
sec_pt = stack([[n, ((nm+1)*n)%2, 0] for n=0:ne])
sgsp = BuildSegSpaces(nm*2, sec_pt, qnd, GetLzLpTerms(nm,2),
    GetC2Terms(nm,2,:SU), [Float64[x*(x+1)] for x=0:2])

pair = GetPairingMod(nm,2,[0 1;0 0])
den = GetDensityMod(nm,2,[1 0;0 1])
nn = SingleSegCouple(2,1,GetDenIntTerms(nm,2),[0,0,0]) +
     SingleSegCouple(2,2,GetDenIntTerms(nm,2),[0,0,0]) +
     2*CoupleDecomps([den,den],ConvPsPot(RecoupleAngMom(s,[1]))...,[0 0;0 0;0 0])
dd = SingleSegCouple(2,1,GetPairIntTerms(nm,2,[0 1;0 0]),[0,0,0]) +
     SingleSegCouple(2,2,GetPairIntTerms(nm,2,[0 1;0 0]),[0,0,0]) +
     CoupleDecomps([pair',pair],ConvPsPot(s,[1])...,[2 -2;0 0;0 0]) +
     CoupleDecomps([pair,pair'],ConvPsPot(s,[1])...,[-2 2;0 0;0 0])
hterms = nn - 0.9437*dd
local_c2 = GetC2Terms(nm,2,:SU) + 0.5*GetPolTerms(nm,2)
c2base = SingleSegCouple(2,1,local_c2,[0,0,0]) +
         SingleSegCouple(2,2,local_c2,[0,0,0])
function make_c2(coeff)
    return c2base +
        CoupleDecomps([den,den],ConvPsPot(Dict([2s-l=>coeff for l=0:2s]))...,
                       [0 0;0 0;0 0]) +
        CoupleDecomps([pair',pair],ConvPsPot(Dict([2s-l=>-1 for l=0:2:2s]))...,
                       [2 -2;0 0;0 0]) +
        CoupleDecomps([pair,pair'],ConvPsPot(Dict([2s-l=>-1 for l=0:2:2s]))...,
                       [-2 2;0 0;0 0])
end
c2old = make_c2(-0.5)
c2new = make_c2(cross_density_coefficient(nm))

function apply_comm(h,c,x)
    hc = h*(c*x)
    ch = c*(h*x)
    return norm(hc-ch)/max(1,norm(hc),norm(ch))
end

records = Any[]
for (sa,sb,l) in ((0,0,0),(0,1,1),(0,0,2))
    spaces = [sgsp[sa+1],sgsp[sb+1]]
    cpsp = BuildCompSpace(spaces,[ne,0,0],2*l)
    cpsp.dim == 0 && continue
    h = BuildCompOperator(cpsp,hterms,BuildSegOperators(spaces,hterms))
    old = BuildCompOperator(cpsp,c2old,BuildSegOperators(spaces,c2old))
    new = BuildCompOperator(cpsp,c2new,BuildSegOperators(spaces,c2new))
    Random.seed!(4000+100*nm+10*sa+sb+l)
    x = randn(cpsp.dim); x ./= norm(x)
    comm_old = apply_comm(h,old,x)
    comm_new = apply_comm(h,new,x)
    change = norm(old*x-new*x)/max(1,norm(old*x))
    if cpsp.dim <= 400
        hm = Matrix(h;disp_std=false)
        cm = Matrix(new;disp_std=false)
        cmin = minimum(eigvals(Symmetric(cm)))
        hev = eigen(Symmetric(hm))
        energies = hev.values[1:min(6,length(hev.values))]
        vectors = hev.vectors[:,1:length(energies)]
    else
        cmin = GetEigensystem(new,1;issymmetric=true,tol=1e-9,disp_std=false)[1][1]
        nst = min(6,cpsp.dim)
        energies,vectors = GetEigensystem(h,nst;issymmetric=true,tol=1e-9,disp_std=false)
    end
    labels = Float64[]; residuals = Float64[]
    for j in eachindex(energies)
        v = Vector(@view vectors[:,j]); cv = new*v
        label=dot(v,cv)
        push!(labels,label)
        push!(residuals,norm(cv-label*v)/max(1,norm(cv)))
    end
    rec = Dict("N"=>nm,"block"=>string((sa,sb,l)),"dim"=>cpsp.dim,
               "original_comm_action"=>comm_old,
               "corrected_comm_action"=>comm_new,
               "old_to_new_action"=>change,"c2_min"=>cmin,
               "energies"=>collect(energies),"c2_labels"=>labels,
               "c2_residuals"=>residuals)
    push!(records,rec)
    println(rec)
    flush(stdout)
end

if isodd(nm)
    all(r["old_to_new_action"] < 1e-12 for r in records) ||
        error("Odd-N original Casimir changed")
else
    all(r["corrected_comm_action"] < 1e-8 for r in records) ||
        error("Even-N corrected Casimir does not commute")
end
all(r["c2_min"] > -1e-7 for r in records) || error("Casimir has negative eigenvalue")
open(ARGS[2],"w") do io
    TOML.print(io,Dict("N"=>nm,"cross_density_coefficient"=>cross_density_coefficient(nm),
                       "records"=>records))
end
