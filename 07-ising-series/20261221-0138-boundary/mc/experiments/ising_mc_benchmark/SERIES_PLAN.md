# SERIES_PLAN.md — Independent Poisson projector v1

Bind unchanged ONEGAP_CONTRACT.md and SERIES_STAT.md in full.
Base snapshot 38209b06258dd66a9fd498a7298ffaf11b2af478.
All earlier auxiliary-field methods and criteria remain unchanged.
This document grants no execution, advancement or release permission.

## Physical construction

Use N=Ne=5 and the single contract coupling. Ordered up/down projectors
use normalized y and (i-j)y within each orbital-sum sector, with no half
factor or offset. Antisymmetric pairs decompose into J=1,3. The singlet
multiplicities are (1,1,2,2,1,1), giving four states per exchange parity.

In the ordered down-particle/up-hole convention use A=I/sqrt(10) and
B=(sqrt(3/7)P3-sqrt(7/3)P1)/sqrt(10) on antisymmetric pairs. For induced
one-body generators F, the filled-shell contraction gives

    U(C)=2(9V0+7V1)C/5-sum_abij U_abij F_bj C F_ai.

Thus u1=14V1/5, uA=21V1/5 and v=-sqrt(21)V1/5 <= 0.
Compute uB by contraction including both ordered projectors.
The simultaneous B and exchange-partner reversal preserves the ladder
phase. Vacuum-fixed exchange has coefficient i^5(-i)^(2S)=+1 for both
S=5/2 and S=1/2. The folded field diagonals are -3ph and -ph, with
remaining links -sqrt(5)h and -sqrt(8)h.

The normalized folded even trial is (1,sqrt(5),sqrt(10),0)/4.
Multiply its components by (5,3,1,0)/sqrt(5) for the odd trial.
The signed factor 5-2k follows from coherent in-place replacements
before parity folding and preserves all odd bra-ket cross terms.

## Exact stochastic normalization

For each parity use a=max diag(H), G=aI-H, q=max row sum(G), R=G/q.
G is nonnegative and R is symmetric substochastic. Independent layer
orders have law Poisson(q dt). Their sum n has law Poisson(q beta).

    exp(-beta H)=exp(beta(q-a)) E[R^n].

Contract every realized power without truncation. Commutation of H and R
gives t^T R^L H R^M t=t^T H R^(L+M)t. Independent validation checks
K_n=aD_n-qD_(n+1). The mesh introduces no Trotter bias. Here t_0>0
and R_00>0 imply D_n>0 for every finite n, so a computed zero signals
arithmetic failure. No weight repair or uncertainty floor is permitted.

## Execution and sealed schema

Only ROOT may authorize each separate single-thread ResearchCluster epyc9755
allocation after the applicable independent locks and prechecks.
Use Python 3.9.25 and NumPy 2.0.2 with the inherited isolation, provenance,
private permissions and sealed stream requirements.

    python -B -E -s series.py pilot ABS_PATH_TO_MC_DIR

Supply a fresh absolute output directory whose parent already exists.
The sole stage argument follows pilot, warm, middle, long, fine in order.
All stage budgets, streams, transition gates and stopping rules are
exactly SERIES_STAT.md. Each transition requires separately locked PASS
and new authorization. No automatic stage progression or retries.

even.jsonl and odd.jsonl contain one array per draw in generation order

    [index, orders, left, right, D, K]

Indices run from -discard through 511. Orders contains every layer count.
Left and right are the respective half sums. D=t^T R^n t and
K=t^T H R^n t are reduced moments, including for discarded draws.

summary.json records configuration, versions, schema, gap and both trials.
Each trial records seed, parity, layers, H, normalized trial, rate q,
shift a, absolute_prefactor F=exp(beta(q-a)), D_reduced and K_reduced
as retained means. Z=F D_reduced and K=F K_reduced are absolute.
E=K_reduced/D_reduced and gap=odd.E-even.E.

Independent comparison reconstructs all diagnostics from sealed raw
records under unchanged SERIES_STAT.md and ED_REFERENCE_SCHEMA.md.
Retain partial files and failures. Missing evidence, warnings, arithmetic
loss or failed gates stop advancement. No reference input enters MC.
