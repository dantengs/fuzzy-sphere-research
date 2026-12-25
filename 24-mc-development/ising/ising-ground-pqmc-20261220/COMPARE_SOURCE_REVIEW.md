# Ground r1 mechanical comparator review

CLEAN. **ready_for_comparison = true** after both output locks and authorization. No blocking decision discrepancies. Static source inspection only. No physical outputs opened or numerical code run.

- compare_ground.py:31–69,100–165,195–227 retains 36 keyed ED rows and 3456 MC rows for 288 tasks × three groups × two block lengths × two observables. Missing slots, partial samples and failures block passage. Nonfinite measurements serialize blank or null. Both ED failure cells must explicitly be empty. Point, coupling, time, source and MC task/start/warmup identities match the producers. Seed metadata is retained, with stream assignment fixed by ground.py:142–158.
- Lines 166–216 match ground.py:111–176. Sample indices 0,4,5 supply phase, condition and acceptance. Summary order is phase,E,x. Covariances use [0,j] and [1,2]. Mixing order is log modulus, phase, E influence, x influence. Acceptance is chain-wide. Finite statistics, positive delete denominators, g and ESS cover both blocks. Both E/x SEs must be positive with 256/128 in [.60,1.65]. Phase minus four SE, precision, bias and deletion caps use 256. Block 128 rows repeat the primary decision without an independent agreement gate.
- Lines 83–141 implement a=sqrt(q), da=min(1,orth+2 eta/(gap−2 eta)), B=5|h|+6 max(9.5,|V1|) and uncertainties eta, 2 da/a, 2 B r, 2 r. Support interval, amplitude, integer multiplicity, width, separation, residuals and inclusive 1e−8 limits match REFERENCE_DIAGNOSTICS.md. Continuous beta 2 and 4 offsets must each meet (.07,.014). These are numerical consistency estimates.
- Lines 217–279 apply min(cap,4 SE+allowance), using the MC SE against fixed references and hypot for paired chains or halves. Full chains face finite ED at every depth and ground ED at 2 and 4. Required contrasts comprise 576 halves (.24,.048), 864 start/warm pairs (.18,.036), 288 steps and 144 deep pairs. The first two use zero allowance. Step, deep and ED comparisons use (.14,.028) with (.04,.008) allowance. Total 1872 required plus 288 descriptive earlier-depth contrasts gives 2160. All 144 sample-SD versus twice RMS SE checks gate. Local, reference, required contrast, spread and input checks combine conjunctively.
- Lines 280–310 limit interpretation to single-boundary E and x. No pooling or sector, G/K or CFT claim.

MC a528f5d6868f24850786f77f04aa8ca3aa39139f  
ED 58f44b35f02e865319e8653f6f7ba7d528c1aece

```
f00364307d795f9bae64f15ab0e222863566802c38df99ff0b9d00f5e8d32f53  compare_ground.py
c7fe6ddfdeacb4290416998a080b83ab65a50a1b2b3817b25844239bee74b56a  COMPARE_GROUND.md
3b3174d838ef29a987294550a5f2d4fb5382cac06a9328d0d4ce74caecc7708b  REFERENCE_DIAGNOSTICS.md
b44944cce9a7081d1341d1e1ff0e1e3f6d0309319a7529f37c00ab3b2534ebc0  ground.py
f930809b0d3f69505b757cf2d415f713727d99f5bd4d5393b97a89889d460886  PLAN_GROUND.md
3892ff2bd2bfab69a528fe454ce53c37c23b08e656b33590e49b1ec9a5e960a3  GROUND_CONTRACT.md
1f733b397ef260af0bbf2e18235c209bca8bc0e46886b789866c09350cc3a26d  ground.jl
```