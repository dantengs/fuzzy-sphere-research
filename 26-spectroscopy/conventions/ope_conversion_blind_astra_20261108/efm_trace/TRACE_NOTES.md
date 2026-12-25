# Fresh raw EFM to Spectrum trace (2026-11-08)

Read inputs only: production `EFM_v1/EFM_SE_0.613734575252_2.25838827072_1.46401737277_0.294245844525_1.26168944318_0.686957170616_0.267598288143.m`, the paired `Spectrum_...m`, its production spectrum log, and simpleboot package source. No previous conversion output, manuscript, reports, or analysis scripts were read. `trace.py` was freshly written; it pairs every raw block and Spectrum channel in file order, asserts equal per-block row counts, and exports their direct numerical values in `direct_raw_parsed_pairs.json`. Diagnostic output uses IEEE double precision only; source data are untouched.

## Exact parser behavior

Source: `D:/github/images/simpleboot/Packages/AutoCB3.m`.

- 867–874: import raw file, remove `"objective"`, map zero-based raw block index `j` to `GapConfig[[j+1]]`.
- 870–883: ordinary and IndividualOperator entries map `x` to `Delta=x+gap`; interval entries map to `min+x(max-min)/(1+x)`.
- 885–886: prefactor is `Prefactor[ch,spin]` evaluated at Delta; interval blocks additionally multiply by `(1+x)^(-maxdegree)`.
- 888–901: `ope` is the raw second entry, a vector. Multiply it by `rescalefactor / identityOPE`. `identityOPE=1` is initialized at line 861 and never changed. The rescale factor is exactly 1 for IndividualOperator or non-`op` channels, otherwise `1/Sqrt[prefactor]`; an infinite prefactor yields zero.
- No component square root, absolute value, sign choice, vector normalization, division by a fitted identity amplitude, or group-dimension factor occurs here. The sole square root is that of the common rational/exponential conformal-block prefactor. All relative signs are retained.
- 983–985: parser result is saved directly as Spectrum.

The raw special `V$theta` block amplitude is 1.0858373790037257 and remains exactly that value in Spectrum; it is not used to divide the other blocks. Interpretation of that special channel and of its constituent external couplings belongs to the production crossing/parameter definition, outside this parser trace.

## Independent prefactor formula check

AutoCB3.m 151–152 and 181–186 give

`P(Delta,L) = (4 rstar)^Delta / product_p(Delta-p)`, `rstar=3-2 sqrt(2)` (Bootstrapper.m:82).

Full poles (GenericScalarBlock.m:322–327): `{1-L-n: n=1..kappa}`, `{d/2-n: n=1..floor(kappa/2)}`, `{L+d-1-n: n=1..min(L,kappa)}`.

No-fake poles (AutoCB3.m:144–149): use even n in first/third lists and unchanged middle list.

Directly comparing those package formulas against the raw-to-parsed ratios identifies kappa=18, full poles for V and T, no-fake poles for S, with d=3. This is a numerical identification, not a read of production block configuration. Using this formula reproduces all 10 V scalar rows, 12 S scalar rows, 14 S spin-two rows, and 12 T scalar rows within 2.0e-14 relative error in double precision.

## Numerical examples

Stress candidate, raw block 20, `Channel[op[op,"S",1,1],2]`, x=0, Delta=3:

raw = (-3.8172787087751585e-10, -4.5197087134393505e-9, -1.0561583636060423e-9)

Spectrum = (-0.20306432596013932, -2.4043086016247943, -0.5618350206386702)

common multiplier = 531960963.4301397.

V scalar, block 1, x=0, Delta=3:

raw = (1.5235327526285504e-14, 1.3690774994759842e-14)

Spectrum = (0.08842621337516188, 0.07946159272711903)

common multiplier = 5804024444016.722.

Next V scalar, x=0.561386753406139, Delta=3.561386753406139:

raw = (4.320993092230353e-14, 1.3481455410654372e-14)

Spectrum = (0.7659685527759282, 0.2389814255611783).

T scalar, block 37, x=0, Delta=4:

raw = (-2.2000535758819438e-15, -2.018545442993789e-14, -1.4177215749198396e-14)

Spectrum = (-0.08746536549321567, -0.8024932523079183, -0.5636296182845099)

common multiplier = 39756016149812.664.

Next T scalar, x=1.003380949878154, Delta=5.003380949878154:

raw = (-2.022730184639591e-18, -2.782353283805098e-15, -1.1729095932157272e-15)

Spectrum = (-0.00043252234294536315, -0.5949532816348081, -0.250804387640634).

## Scope limits

The parser treats the EFM second entries as linear amplitude vectors. This direct source trace does not establish how the upstream spectrum executable extracted each signed vector from a PSD matrix; that executable's exact production source was not supplied/read. The current parser source plus its numerical agreement with production outputs is strong evidence for the production mapping, but not proof of the historical executable version. Component physical names, invariant-tensor normalization, and further conversion to fuzzy-sphere component OPEs must come from the fixed production crossing basis, not from this parser. In particular, this trace alone cannot justify any extra square root, absolute value, or factor depending on SO(5) representation dimension.
