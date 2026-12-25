# Ising benchmark ED source candidate

Agreed with BENCHMARK_CONTRACT.md r1, the exact blob at
4cf505c75a68e8df489eadfcd289346ccb511c14 in
experiments/ising_mc_benchmark/BENCHMARK_CONTRACT.md, SHA-256
66c1f6e8a572bca8371772bfa889eefc44b5105347cfd6be6e5770c25a0ccb34.
Julia 1.11.7, registered FuzzifiED.jl 2.0.1, upstream
877d1403f97a7044645af48df5caa8cd0e211a8a, tree
c2b1d1622d0b8d9d652a19cf19b341de4e673385. Standard LinearAlgebra and
Random only in addition. No other reference implementation.

## Run order

Independent review and joint authorization precede physical execution.
N=5 first. From a private ED directory on the assigned epyc9755 queue,
with SRC the absolute directory containing run.jl, OUT a fresh absolute
child directory and PIN the deployed commit, the launch form is

    sbatch "$SRC/n5.sbatch" "$SRC" "$OUT" "$PIN"

The script requests one CPU, 4 GiB and 30 minutes. It runs all nine
points. Record the pin, settings and allocation before launch. Keep
stdout, stderr and results private. Release N=5 comparisons first after
lock. Only after acceptance use the same Julia invocation with size 10
and later 15 in separate allocations and fresh directories. Reassess
memory and wall time before those jobs. No larger size is auto-launched.

## Sign and scale

Use nm=N, nf=2, no=2N, Ne=N, 2M=0, one-based site 2i+1+flavor.
In screened src/models/opterms.jl GetIntMatrix entry [a+1,b+1,j+1]
infers i=a+b-j. Its two 3j factors are ordered (a,b) and (i,j).
For index l the common Clebsch-Gordan phase cancels and 2J+1 supplies
the product normalization, J=N-l. Lowering the stretched pair yields
the binomial square-root weights. Lowering the antisymmetric top pair
gives the same weights times i-j. Check the full ordered blocks against
both normalized outer products at every point. GetDenIntTerms with
up and down diagonal projectors inserts c†_au c†_bd c_jd c_iu exactly
once. Unlike flavors have zero contraction. No half, constant or shift.
GetPolTerms multiplies Pauli X by -h. Use V0=9.5, V1=1.8,2.0,2.2
in each row h=2.844,3.160,3.476, point=3*row+column from zero.

GetFlavPermQNOffd exchanges flavors with fermionic signs. GetRotyQNOffd
reverses orbitals with phase (-1)^i per creator. At M=0 this rotation
acts as (-1)^L. On singly occupied determinants the orbital phases
cancel the sign of reversing creator order. Thus the uniform, linear
and quadratic weights have rotation signs +,-,+. The plus product
has X=+ and every single-minus insertion has X=-. The coefficient for
a down bit at the insertion flips sign. Project the ascending-creator
expansion into Basis using conjugate cffac. Check orthonormality and
GetL2Terms eigenvalues. Different exact symmetry blocks give zero
cross entries. Compute the same-block L0-/L2- entries explicitly.

## Targets and interpretation

The declared range is ordinal one per L0+, L0-, L1-, L2- at M=0.
N=5 diagonalizes L² then each requested H block completely. Check
Hermiticity, commutation and full-space residuals. At beta 0.01 and
0.02 use the complete block eigensystem to form exp(-beta H/2)V
and compare both bilinear forms against a direct full-time matrix
exponential. No trace scaling. This path has no random seed.

N=10,15 use sparse OpMat with X and rotation symmetry. Search the
lowest 12 per discrete block via GetEigensystem (ARPACK, ncv=40,
tol=1e-12). Xoshiro seed 20261220+1000N+10p+first one-based column
in the block. Split near ties (adjacent spacing <=1e-9) with L².
Check original H and L² residuals in ascending order. Stop assigning
minima at an unresolved group. A finite search and numerical residuals
cannot certify that no root was missed. Missing sectors are reported.
For finite time apply the exponential series to sparse matrix actions
through degree 48 and compare against degree 40. The half-time operator
norm argument is bounded by 0.01*(9.5 floor(N²/4)+3.476N) < 6 since
each unlike pair has interaction norm at most 9.5. The tail from order
49 is bounded by 6^49/49! divided by (1-6/50) before roundoff.
No dense many-body matrix is built for these sizes. Sparse storage and
the Krylov basis may still exceed resources, particularly at N=15.

Each point CSV has eight rows. energy and gap are absolute sector
minimum and signed difference from L0+. finite and finite_gap refer
to K_aa/G_aa. bias=finite-energy. eigen_residual is the larger H or
L² vector residual (limits 1e-9 dense and 1e-7 sparse). time_check is
the maximum of G,K cross-check and off-diagonal Frobenius errors
(limit 1e-9). Failures have separate reason columns. Blank derived
differences can also indicate a failed L0+ reference. Exclude flagged
values from quantitative agreement. JSON retains ordered absolute
G,K with null for unavailable entries. Missing rows are initialized
before the first point. Treat truncated or missing files after a hard
stop as unavailable. Keep final aggregates only. Compare every point
and time to the same finite target independently of the Ritz bias.
No eigenvectors, tensors or intermediate trajectories are saved.
