#!/usr/bin/env julia

# Physics gate for the local density² / symplectic-pair² mapping. Run with the
# pinned Zhou FuzzifiED project. Failure prevents N10 KK projection.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Random
include(joinpath(@__DIR__, "ZhouGenerator.jl"))
using .ZhouGenerator

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true

function model(N)
    ne = 2N
    qnd = [GetNeQNDiag(2N), GetLz2QNDiag(N, 2),
           GetFlavQNDiag(N, 2, [1, -1])]
    sec_pt = stack([[k, ((N + 1) * k) % 2, 0] for k in 0:ne])
    seg = BuildSegSpaces(2N, sec_pt, qnd, GetLzLpTerms(N, 2),
                        GetC2Terms(N, 2, :SU), [Float64[s * (s+1)] for s in 0:2])
    spaces = Dict((s,t,l) => BuildCompSpace([seg[s+1], seg[t+1]], [ne,0,0], 2l)
                  for s in 0:2 for t in s:2 for l in 0:3)
    density = GetDensityMod(N, 2, [1 0; 0 1])
    pair = GetPairingMod(N, 2, [0 1; 0 0])
    spin = (N - 1) / 2
    Hden = SingleSegCouple(2, 1, GetDenIntTerms(N,2), [0,0,0]) +
           SingleSegCouple(2, 2, GetDenIntTerms(N,2), [0,0,0]) +
           2CoupleDecomps([density,density],
                          ConvPsPot(RecoupleAngMom(spin,[1]))...,
                          [0 0;0 0;0 0])
    Hpair = SingleSegCouple(2, 1, GetPairIntTerms(N,2,[0 1;0 0]), [0,0,0]) +
            SingleSegCouple(2, 2, GetPairIntTerms(N,2,[0 1;0 0]), [0,0,0]) +
            CoupleDecomps([pair',pair],ConvPsPot(spin,[1])...,[2 -2;0 0;0 0]) +
            CoupleDecomps([pair,pair'],ConvPsPot(spin,[1])...,[-2 2;0 0;0 0])
    spaces,Hden,Hpair
end

function affine_probe(reference, candidate, dimension; seed)
    rng = MersenneTwister(seed)
    X = hcat([normalize(randn(rng, dimension)) for _ in 1:3]...)
    Y = hcat([reference * X[:,j] for j in axes(X,2)]...)
    Z = hcat([candidate * X[:,j] for j in axes(X,2)]...)
    design = hcat(vec(Z),vec(X))
    coeff = design \ vec(Y)
    residual = norm(design * coeff - vec(Y)) / max(norm(Y),eps())
    coeff,residual
end

function gate(N)
    spaces,Hden,Hpair = model(N)
    integral = generator_integral_candidates(N)
    worst = 0.0
    for (s,t) in ((0,0),(0,1),(1,1))
        source = spaces[(s,t,0)]
        source.dim == 0 && continue
        for (name,reference,candidate) in
            (("density",Hden,integral.density_squared),
             ("pair",Hpair,integral.symplectic_pair_squared))
            R = BuildCompOperator(source,reference)
            C = BuildCompOperator(source,candidate)
            coefficient,error = affine_probe(R,C,source.dim;
                                             seed=20260905+N+10s+t)
            println("N=$N block=($s,$t,L0) $name affine=$(coefficient) residual=$error")
            worst=max(worst,error)
        end
        target=spaces[(s,t,1)]
        target.dim == 0 && continue
        c=generator_candidates(N)
        for (name,terms) in pairs(c)
            op=BuildCompOperator(source,target,terms,2)
            rng=MersenneTwister(20260906+N+10s+t)
            x=normalize(randn(rng,source.dim))
            y=op*x
            all(isfinite,y) && norm(y)>1e-12 || error("Rank-one $name action vanished or diverged")
            println("N=$N block=($s,$t) $name L0→L1 norm=$(norm(y))")
        end
    end
    worst < 1e-9 || error("Integral/operator-content gate failed: $worst")
    println("PASS N=$N integral gate worst=$worst")
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    for N in (4,6)
        gate(N)
    end
end
