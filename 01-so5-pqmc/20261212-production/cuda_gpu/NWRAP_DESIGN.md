# Deferred frame transport in projector AFQMC: decision note (WP4)

**Decision:** retain `n_wrap=1` in production. Prototype `k=2` for pCN only, initially without unequal-time measurements. Do not skip a Metropolis target, certify an interior cut as if its columns were orthonormal, or count reduced QR calls as measured speedup. No CUDA implementation or GPU timing was performed for this note.

## Local FP64 experiment

Independent standard-normal auxiliary fields, not equilibrium samples or worst-case bounds. At each `(N,dt)` we drew 128 independent four-layer blocks, `g=1`. Prefixes within a block are paired; the same fields were reused for the two time steps. Windows Python 3.14, NumPy 2.4.6, SciPy 1.18.1, `OPENBLAS_NUM_THREADS=1`. Each entry is median / 95th percentile / sample maximum (linear quantiles). `P=B_k ... B_1`; row 1 measures an individual layer. Largest singular value and reciprocal smallest singular value were measured separately; their triplets agree to the precision printed, as expected for this metric. Defect is absolute Frobenius norm, not divided by dimension.

| N | dt | k | norm(P) and norm(inv(P)), each | cond2(P) | J defect (units of 1e-15) |
|---:|---:|---:|---|---|---|
|16|.04|1|1.634/1.828/1.950|2.671/3.340/3.803|1.540/1.859/1.947|
|16|.04|2|2.009/2.334/2.538|4.036/5.449/6.441|3.038/3.766/4.387|
|16|.04|3|2.402/2.754/3.403|5.769/7.585/11.58|4.196/5.297/6.122|
|16|.04|4|2.748/3.475/3.894|7.552/12.08/15.17|5.429/6.843/7.871|
|16|.02|1|1.417/1.534/1.608|2.008/2.353/2.587|1.272/1.631/1.914|
|16|.02|2|1.636/1.821/1.924|2.678/3.318/3.702|2.463/3.130/3.481|
|16|.02|3|1.853/2.043/2.386|3.434/4.174/5.695|3.281/4.157/5.646|
|16|.02|4|2.032/2.370/2.586|4.127/5.619/6.685|4.144/5.264/5.555|
|48|.04|1|1.741/1.925/2.042|3.030/3.706/4.168|3.971/4.482/4.752|
|48|.04|2|2.191/2.478/2.720|4.803/6.143/7.400|8.104/9.019/9.670|
|48|.04|3|2.630/3.058/3.456|6.916/9.350/11.95|11.64/12.85/13.87|
|48|.04|4|3.134/3.628/4.598|9.822/13.16/21.14|15.04/17.17/18.85|
|48|.02|1|1.482/1.592/1.661|2.197/2.534/2.758|3.352/3.942/4.624|
|48|.02|2|1.743/1.903/2.029|3.038/3.620/4.117|6.774/7.708/8.784|
|48|.02|3|1.965/2.194/2.368|3.861/4.813/5.605|9.335/10.54/11.27|
|48|.02|4|2.205/2.465/2.809|4.863/6.076/7.890|11.43/12.84/13.61|

Reproduce the recorded rows from the repository root (repeat with each parameter pair):

```python
import numpy as np
from scipy.linalg import expm, svdvals
from so5_sphere_qmc.banded import BandedChannels
from so5_sphere_qmc.stabilization import check_layers

def measure(n, dt):
    channels = BandedChannels(n, 1., dt)
    rng = np.random.default_rng(4242 + n)
    metric = np.diag(np.tile([1., -1.], n))
    rows = [[] for _ in range(4)]
    for sample in range(128):
        fields = rng.standard_normal((4, channels.n_fields))
        layers = np.array([expm(gen) for gen in channels.assemble(fields)])
        check_layers(layers)
        product = np.eye(2*n)
        for index, layer in enumerate(layers):
            product = layer @ product
            sigma = svdvals(product)
            defect = product.conj().T @ (metric.diagonal()[:, None]*product) - metric
            rows[index].append((sigma[0], 1/sigma[-1], sigma[0]/sigma[-1], np.linalg.norm(defect)))
    return [np.percentile(row, [50, 95, 100], axis=0) for row in rows]
```

Second diagnostic on these same prefixes: for `Q=eye(2*N,dtype=complex)[:,::2]`, start a fresh `FrameTransport(Q)` and `advance(P)`. At N=48, dt=.04 the largest reported endpoint radii for k=1..4 were `3.55e-11, 4.70e-11, 5.58e-11, 6.52e-11`; the minima of `svdvals(Q.H @ P @ Q)[-1]/norm(P,'fro')` were `.0930, .0839, .0765, .0690`. At N=16, dt=.04 the corresponding min ratios were `.159, .144, .125, .113` (max radii `3.74e-12` through `6.90e-12`). At dt=.02, k=4 minimum ratios were `.140` and `.0832` at N=16 and 48. The endpoint radius certifies the *rounded supplied matrix*, not the exact product of supplied layers. These short bare cuts show no intrinsic collapse of Weyl margin, but say nothing conclusive about nearly orthogonal long-path or bridge cuts, history amplification, or GPU SVD frequency.

## Preserve each target, not just the block determinant

Use the current forward sweep convention in `sampler.cuh::update_slice`: at slice j use the suffix at cut j+1 (old, not-yet-updated layers) and the prefix at cut j (accepted layers). For block [a,b), independently certified endpoint frames are `Q_R(a)` and `Q_L(b)`. Build suffixes backwards from b by adjoint multiplication; stream the prefix forwards from a. For old and proposed layer X form `O_X = U_L(j+1)^H X U_R(j)`. Advance `U_R` with the **selected** B, never the rejected proposal. At b use one full transport from a with the ordered selected product. Backward preprocessing uses the reverse adjoint order. Clip short blocks at path ends, the midpoint bridge rotation, and mandatory measurement/checkpoint cuts; never propagate a bare prefactor across a bridge split.

Raw columns already include the interior triangular volume factors: use only boundary log volumes in the branch target and use the proper branch's boundary volume relative to bare. A right change of occupied basis multiplies the determinant by that basis determinant; it cancels between two proposals of one branch, **not** in a sum of differently gauged branch weights. Reset proposal-cache validity at changes of representation. For unequal-time measurements `measure_pairs` requires cut coordinates and selected per-slice triangular factors; initially rerun the certified `k=1` path on measured configurations, not an interpolation between boundaries. Include its cost in production comparisons.

## Fail-closed certificate, before acceptance

- Keep individual J checks and existing arithmetic rules. For exact J-unitary factors `P^-1 = J P^H J` (J has alternating signs); for the computed product D=`P^H J P-J`, the inverse residual of `J P^H J` is at most `||D||`. Only a directed upper bound `<1` gives an inverse bound `||P||/(1-||D||)`; do not substitute the adjoint as an exact inverse. Accumulate product formation error separately: `e_next <= ||B|| e_prev + e_gemm`, with operandwise complex dot-product bounds and an absolute subnormal term. Include input uncertainty if the certified reference is not the stored layer. Check the defect with its own GEMM roundoff; a small observed defect alone cannot detect reversed factors.
- Propagate aligned absolute frame errors at interior cuts: start from the boundary graph enclosure (exact frame represented in the boundary gauge), multiply by each accepted layer norm and add local GEMM error. For computed raw columns with norm bounds `l,r` and errors `eL,eR`, two-sided Weyl perturbation is bounded by `||X||(eL*r + l*eR + eL*eR) + e_form`, plus `(l+eL)(r+eR)eX` if X has uncertainty. Include both rounded target GEMMs. Use the *unnormalized* scale `l*||X||*r` for bridge screening, not the normalized scale 1. Round upper bounds up, lower bounds down; do not normalize errors by small observed overlap norms.
- Neumann residual on the formed overlap proves only `(1-residual_upper)/inverse_norm_upper` as a lower bound. Require strict separation from the new Weyl budget (and existing bridge floor); otherwise run the existing SVD classification with that budget. SVD cannot rescue uncertain frames: if unresolved, replay the block from its certified boundary with `k=1` before committing a decision. Reuse identical random draws and selected prefix; no second Metropolis draw or partial stats commit.
- At boundaries, extend full transverse `FrameTransport` (including P,S history, both bases, log volume) with the accumulated product error in **all** affected occupied/transverse block bounds. For reduced Banach coefficients require positive linear denominator, outward `4*a0*a2 < 1`, small-root upper radius `<1e-5`, and `2*a2*radius < 1`. Never reset history at QR. The local trial above is not a proof of this extension. At cuts 0, midpoint and L compare independently reconstructed physical log determinants (boundary volumes plus cut determinant); retain the existing cross-slice and idempotency gates. Do not compare raw LU pivot logs across different gauges. Preserve the existing down-sector duality and LU coordinate checks.

## Cost envelope and release gate

Estimated real FP64 algebra, **not counters**: one complex `(2N,2N) x (2N,N)` local frame multiply costs `32 N^3`; a full-layer product costs `64 N^3` per extra factor. For a length-k direction/block with one branch, a straightforward design spends `(k-1)*(32+64)*N^3` in extra local frame and product formation work (per-direction; reuse shared physical products across branches). The legacy transport model is about `309 N^3` small or `300 N^3` large per full advance. Thus for k=2 net model saving per direction per layer is about `(309-96)/2*N^3` or `(300-96)/2*N^3`: 0.44 M real FLOPs at N=16 or 11.3 M at N=48, before certificate, suffix storage, boundary fragmentation and measurement replay. Count actual forward/backward branch multiplicities, not one QR per Markov step. Proposal expm, both targets and midpoint measurements are not removed.

Shared v3 CUPTI, pure pCN `L=40,w=1,s=1,bw=.25`: N=16,C=1024 fused advance 437 ms / 771 ms summed device time. N=48,C=256 WY 479 + triangular inverse 199 + transport-local 109 = 787 ms / 2441 ms. Do not credit the mixed 475 ms GEMM bucket or the 385+136 ms exponential solve/factor bucket to skipped QR. At k=2 ideal halving of the *named buckets* yields 218.5 and 393.5 ms/run, or 2.67 and 19.21 us per nominal updated chain-slice (`2*40*C`). These include setup/backward work present in the profile; they are not event predictions. Gross fractions 28.3% and 16.1%, before replacement work. At k=4 the analogous gross figures are 4.00 and 28.82 us. V3 CUDA-event slice times are separately 7.59 and 94.5 us; do not add unlike clocks or divide these by CUPTI shares.

For v4 let `T4` be newly measured total device time, `H4` the same removable transport bucket, `G4` added local products/guards/replay. Project `T_wrap = T4 - (1-1/k)*H4 + G4`, not a percentage of the old total. Example sensitivity only: if blocked transport halves the named buckets, k=2 breaks even at `G4=109.25/196.75 ms` or `1.33/9.61 us` per nominal chain-slice respectively. If the N=48 expm solve/factor also halves it subtracts 260.5 ms from the baseline denominator, **zero** from the numerator of wrap savings. Replace these scenarios with paired post-v4 CUPTI and unprofiled event/wall runs. No v4 times or hardware FLOP counts inferred here.

Go beyond an opt-in k=2 prototype only after paired production replay at N=16/48 and both dt values, bare/bridge, including cancellation/near-singular fixtures: identical decisions, unchanged value gates, no silent certificate failures. Record min Weyl separation, max Banach radius, attempts/SVD/replays per cut and branch, J and cross-slice maxima; compare end-to-end outer-wall rates with measurements enabled, cold/spawn costs explicit. Require repeatable positive wall gain exceeding run-to-run spread. Defer k=3/4 until those tests pass. A rare unresolved cut is not license to enlarge a tolerance.
