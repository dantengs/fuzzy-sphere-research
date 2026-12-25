# Ground projection r1 | prospective convergence test

Freeze this source and GROUND_CONTRACT.md after independent review.
This is a prospective method test with fresh streams. Historical values
may be known to the coordinator. Keep sampler and reference separate
through finalization. No pilots, optional stopping or outcome-based retries.

## Physics and implementation

Use only the filled transverse + determinant D. It minimizes the field
term and has scalar orbital and even exchange symmetry. Ground overlap
requires independent verification. No sector spectrum or enlarged basis.

physics.projectors and channels give U_abij=sum_r A_rai B_rbj in signed
Hermitian channels. For independent real standard normals take
z=sqrt(dt/2)(x+i y), v_up=sum z A, v_down=-sum conj(z) B.
In second quantization E zz=0 and E z conj(z)=dt I, hence the quadratic
term of exp(v) gives -dt times the ordered opposite-spin interaction
(the two bilinears commute and reordering yields the contract sign).
Sandwich by exp(dt h X/2) on both sides. Noncommuting channels leave
O(dt²) local and generally O(dt) fixed-beta error. The imaginary scalar
channel commutes with everything, with generator i y sqrt(dt lambda0/(2N)) Ne.
Average it analytically to exp(-beta lambda0 N/4) over the full path.
Its unused Gaussian coordinate is inert. This positive common factor is
included in logmod, cancels from sampling ratios and adds no energy offset.

For layers B1 through BM from ket to bra set R=B_mid ... B1 D,
L=B_(mid+1)† ... BM† D. The path amplitude C is det(L†R) times the
scalar above. Sample Gaussian measure times |C|. A slice proposal
x'=.6 x+.8 noise is reversible under the Gaussian prior. Accept with
min(1,|C'/C|). Sweep direction is a fair coin, making the mixture of
ordered sweeps reversible. Cache all layers. Build opposite QR frames
once per sweep, compare determinants of Qleft† B_i Qright with the same
exterior factors, then advance the chosen layer. Reverse sweeps traverse
the adjoint path, conjugating the amplitude. Restore physical orientation
at measurement. Rebuild only the changed opposite half for the final cut.
At each QR multiply det phases and sum log volumes. At the cut conjugate
the left phase and multiply by the right and overlap phases. Fail rather
than regularize singular cuts or condition numbers above 1e10.

rho=R(L†R)^(-1)L† uses orthogonal frames and a solve. rho_ia contracts
c†_a c_i. X sums both spin off-diagonal traces. The U insertion contracts
rho_iu,au rho_jd,bd - rho_iu,bd rho_jd,au. Measure the original H and X/5.
With s=C/|C| estimate Re mean(s O_local)/Re mean(s), exploiting the
real ensemble expectation. Never replace s by its magnitude. Nodes have
zero target mass but near nodes local ratios can have heavy tails.

Layer proposal and environments adapt dqcp_v2/sampler.py
SlicePCNSampler._local_python and stabilization.py QR history, with
complex volume phases as in convergence.stabilized. Statistics adapt
pqmc.inefficiency and reuse estimates.jackknife. No SO5 squared weight,
bridge or Green identity. This is a workspace implementation, without
verified Meng team source.

## Execution after review

ResearchCluster normal, epyc9755, one CPU per task. Python 3.9.25, NumPy 2.0.2,
SciPy 1.13.1. Independent Julia 1.11.7 and FuzzifiED 2.0.1. From
experiments/ising_mc_benchmark on allocated nodes first run the three
synthetic tests. Only after preflight and freeze run the last command
per array slot with fresh shared OUT and frozen commit REV.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -B test_ground.py
    python -B ground.py "$SLURM_ARRAY_TASK_ID" "$OUT" --source "$REV"

288 tasks 0..287, task=((4p+b)*2+d)*4+c, zero based.

| index | values in order |
|---|---|
| p | all nine contract points |
| b | total beta .5, 1, 2, 4 with theta=beta/2 |
| d | dt .025, .0125 |
| c | cold 512, hot 512, cold 2048, hot 2048 warmup sweeps |

PCG64([2026122901,5,p,b,d,c]). Cold zero fields, hot prior draw.
Keep every subsequent 8192 sweeps including rejections. M=beta/dt
ranges from 20 to 320. Total 306,892,800 slice proposals plus 32,400
initial layers, one 10 by 10 exponential each. Each sweep also costs
2M QR advances plus M/2 more when measured. No throughput assumption.
dt V0 <=.2375, with halving to probe leading errors. Total beta reaches
over eleven inverse field scales and doubles twice from 1. Projection
suppression depends on actual gaps and trial overlaps, not h alone.

## Fixed mechanical comparison after lock

Keep tNNN.json and tNNN.npz including failures and partial scalar rows.
Each row stores complex s,sE,sx and real logmod, midpoint condition,
accepted fraction. No fields. For first and second 4096 and full 8192
use contiguous delete-block jackknife, recomputing ratios jointly for
phase denominator,E,x. NPZ keys group_block_stat with group first,
second,full and block 128,256. Use 256 for comparison (16 or 32 blocks).
Keep value, bias, cov, se, max_delete, g and ess. g monitors logmod,
Re s and real ratio influences Re(sO)-estimate Re(s). Normalize FFT
autocovariances by lag zero, sum positive adjacent pairs starting (0,1)
until first nonpositive within length/4, double minus one, floor one.
Undefined or untruncated fails. ESS=length/g.

Require every chain mean acceptance .10 to .99. In every group require
all g<=64 (block >=4g, ESS>=64 halves and >=128 full), phase minus
4 SE >=.10, positive deletion denominators and finite statistics.
For E,x require positive SE at both blocks with 256/128 SE ratio
in [.60,1.65], absolute 256 bias <=.5 SE and maximum deletion change
<=.8 SE. Require SE <=(.06,.012) full or (.09,.018) halves.
These resolve total energy on a fraction of h and polarization on
a percent scale. All limits below are ordered (E,x), componentwise.

For every point report task, beta, dt, start, warmup, group, E,x,
SE, phase and SE, minimum ESS, acceptance, issues. For each contrast
report IDs, signed delta, quadrature SE, cap and pass or missing reason.
Require absolute differences <= cap AND <=4 quadrature SE plus allowance.
Disjoint halves use approximate independence conditional on mixing.

| comparison at fixed other indices | cap | allowance |
|---|---|---|
| first versus second half | .24,.048 | 0,0 |
| all six full chain pairs including warmup and start changes | .18,.036 | 0,0 |
| full dt pair same c | .14,.028 | .04,.008 |
| full versus continuous finite reference every beta and dt | .14,.028 | .04,.008 |
| full beta 2 versus 4 same c and dt | .14,.028 | .04,.008 |
| full beta 2 and 4 each versus exact ground | .14,.028 | .04,.008 |

Also require four-chain SD <=2 RMS internal SE for each full cell.
Report earlier depth contrasts descriptively. Require verified q>0 above
reference uncertainty, resolved ground multiplicity, residual and target
uncertainties <=1e-8, and continuous beta 2 and 4 each within (.07,.014)
of (E0,x0). Treat references as fixed at that precision. No pooling.
Every missing, failed, unsupported or discordant comparison fails the study.
These screens cannot exclude unseen slow modes, rare poles or common
step bias. No sector or size progression without full ground validation.
