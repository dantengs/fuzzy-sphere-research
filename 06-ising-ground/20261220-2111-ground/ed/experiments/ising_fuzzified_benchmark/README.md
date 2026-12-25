# N=5 projection convergence, independent ED

CONVERGENCE_CONTRACT.md r1 is the exact standalone blob from
7f72bca7ec883d2f5b57dea2a05726d81decce63,
experiments/ising_mc_benchmark/CONVERGENCE_CONTRACT.md, SHA-256
389d462945edba65a65553db66f07db5ac7d802c9d7d976deab813c568bd4d09.
The earlier sector minima were disclosed to the coordinator. This
prospective study uses hidden new finite-time targets. No historical
values enter the calculation. The older BENCHMARK_CONTRACT.md and
large.jl are inactive. Revisit larger sizes only after acceptance.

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
lock. This driver accepts only N=5 on ResearchCluster normal with epyc9755.
Use fresh paths and keep the preceding campaign unchanged.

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

## Absolute normalization and checks

For each label use the lowest absolute eigenvalue after dense L²
resolution and complete dense sector diagonalization. The reported
eigen_residual is the larger of the H and L² vector residual norms
(limit 1e-9). At beta 0.04, 0.08, 0.16, 0.32 and 0.64 the same
continuous ED reference serves both comparison steps 0.0025 and
0.00125 and all repetitions. ED uses no time step or random stream.

For H=U diag(E) U†, set C=U†V. The propagated columns are
W=U diag(exp(-beta E/2)) C. Thus W†W and W†HW have weights
exp(-beta E) and E exp(-beta E) between C† and C. No shifts, trace
factors or column normalization enter the matrices. A direct full-time
matrix exponential independently checks V†exp(-beta H)V and
V†H exp(-beta H)V.

For each entry define sG=sqrt(Gii) sqrt(Gjj) and
sK=sG max(1,abs(Kii/Gii),abs(Kjj/Gjj)) in the contract units.
These scales track the propagated column norms and remain usable
at symmetry zeros. time_check is the block maximum of absolute
discrepancies divided by their respective scales and identically scaled
off-diagonal leakage. Limit 1e-9. The scales affect checks only.

The field norm is bounded by 5h. At most six unlike pairs occur in any
fixed flavor-count subspace and the positive pair operator has norm 9.5.
Hence beta times the Hamiltonian norm is bounded by
0.64 (5*3.476 + 6*9.5) < 48. Float64 exponent range suffices. This
bound does not guarantee relative accuracy. Flag nonfinite matrices,
nonpositive or subnormal diagonal metrics and failed cross-checks.

## Final files

point0 through point8 each have a CSV with 20 rows and JSON with
five ordered full 4 by 4 G,K pairs. Labels are L0+, L0-, L1-, L2-.
energy and finite are the sector minimum and Kaa/Gaa. gap and
finite_gap subtract the respective L0+ value, retaining the sign.
bias=finite-energy and gap_bias=finite_gap-gap. Separate ed_failure
and time_failure columns retain failed checks. A missing L0+ also
prevents derived differences. Blank CSV and null JSON entries denote
unavailable values. Missing rows are initialized before computation.
Keep flagged values descriptive only and report all points. settings.txt
records the source and runtime choices. No eigenstates are written.
