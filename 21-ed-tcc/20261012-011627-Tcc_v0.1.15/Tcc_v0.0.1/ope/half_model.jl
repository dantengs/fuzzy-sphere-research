# Half-sector model; even-N C2 density recoupling phase +1/2.
# Dimensions independently checked by half_dimensions.py.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Printf
using SHA

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true

const DIMS = Dict(4 => (10, 22), 6 => (180, 508), 10 => (394570, 1172134),
                  11 => (3274744, 9750284), 12 => (28586486, 85263014))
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

