# Independent vector ED reference interface

Static proposal, pending independent review and separately authorized execution.

## Provenance

ED base 4b38d211788554bb598158ecfc089fcd439865bc

Branch codex/ising-vector-fuzzified

VECTOR_CONTRACT.md SHA-256
E6DBCDB4DF1CF654E14CCC5CA366E7A9E2942D1682D4D0E8ED5737FFB4927D86

ONEGAP_CONTRACT.md SHA-256
A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A

Julia 1.11.7 and FuzzifiED 2.0.1.
Use the unchanged inherited model.jl beside vector.jl.

The source argument is the lowercase 40-character Git commit of the
independently verified staged source snapshot. The program validates its
syntax only. Independently verify the staged files, inherited model,
contract digests and source pin before acceptance.

No scalar reference input, scalar eigensolution or MC input is permitted.

## Invocation and isolation

    julia --startup-file=no --history-file=no -t1 vector.jl ABSOLUTE_NEW_DIR SOURCE_GIT_PIN check|0.5|1|2

Choose exactly one final argument. Each invocation requires a new
absolute output directory. Never overwrite or reuse an attempt.

The private Slurm launcher must capture and seal stdout and stderr
externally from process creation onward, including Julia startup,
package loading, include failures, warnings, original exceptions and
backtraces. Preserve both streams, exit status and every failed attempt.
Prevent access to intermediate files and sealed diagnostics.

On epyc9755, enforce single-thread execution before initialization.
Set JULIA_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1
and MKL_NUM_THREADS=1 before launching Julia with -t1. Retain the
in-process Julia and BLAS thread checks.

An early process failure may leave no CSV. Missing evidence is failure.

Check is assembly and trial preflight only. It performs angular momentum
and pair-projector algebra, reconstructs the Hamiltonian, verifies the
sector, and checks restriction diagnostics. It does not diagonalize the
physical Hamiltonian or evaluate a physical projection.

Each science stage repeats preflight and evaluates exactly one total
beta. No invocation authorizes another stage. Both MC time steps at
beta 2 use the same authorized continuous reference.

## Physical definition

N=Ne=5, h=3.160, V0=9.5, V1=2.0.

The Hamiltonian contains the unshifted transverse flip and the ordered
up/down pair interaction with J=4 and J=3 projectors. The pair kernel
uses separately normalized binomial and antisymmetric binomial vectors
at fixed orbital sum. There is no factor of one half, vacuum offset,
background term or rescaling.

FuzzifiED constructs the fixed-number basis, physical Hamiltonian,
Casimir and flavor-flip operator. Independent fermionic reconstruction
checks their absolute matrix entries, including signs and diagonal terms.

Exchange fixes the vacuum. Every doubly occupied orbital contributes one
fermion transposition. Ascending orbital order fixes the phase of every
D_i. The coherent trial is sum_i (i-2) D_i / sqrt(10), with i=0 through 4.
Every D_i has a single minus spinor in its original product position.

The filled plus shell is an orbital singlet. The replacement operator
weighted by m is the zero component of an orbital rank-one tensor,
because the orbital coefficient matrix is the single-particle L_z.
Acting on the singlet therefore gives L=1, M=0. The single minus spinor
gives exchange parity -1 and flip charge 3. The direct creation-operator
construction is checked against the inherited boundary function including
its global sign. The component Gram matrix checks normalization.

The independently constructed ladder R obeys [R,R†]=2L_z.
Its Casimir R†R+L_z²+L_z is checked against FuzzifiED. Both raising
and lowering twice annihilate the trial. The single-step squared ladder
norm is fixed by the L=1, M=0 Casimir.

At fixed M=0, K=L²+(I+F)/2 selects the exchange-odd L=1 subspace
at eigenvalue 2. Its dimension is independently checked by subtracting
the odd-parity M=2 count from the odd-parity M=1 count. Each spin-L
irrep contributes one state for every allowed M. This count includes
all vector copies, regardless of their trial overlap.

Only the complete selected vector sector is used for the physical
eigensystem and projection.

## CSV grammar

Headerless UTF-8 text. Comma-separated fields with no quoting.
Positions are one-based within each row. First fields are literal tags.
All rows below are mandatory in the stated order for successful files.

check.csv

    meta,source,contract,julia,fuzzified,stage,N,Ne,h,V0,V1,absolute_total,sum_mi_Di_over_sqrt10,half_beta,L,M,parity,base,parent_contract
    assembly,n,dimension,expected,signs,herm,comm,pairerror,algebra,sector
    trial,phase,charge
    restriction,leak,ob,gamma,Mnorm,A,Ar
    check,pass

reference.csv

    meta,source,contract,julia,fuzzified,stage,N,Ne,h,V0,V1,absolute_total,sum_mi_Di_over_sqrt10,half_beta,L,M,parity,base,parent_contract
    assembly,n,dimension,expected,signs,herm,comm,pairerror,algebra,sector
    trial,phase,charge
    restriction,leak,ob,gamma,Mnorm,A,Ar
    vector,energy,dimension,multiplicity,width,separation,residual,orth,eta,weight,low,high,state,rotational_count
    finite,beta,theta,Z,E,r,u_beta,u_Z,delta
    complete

On a caught stage failure, attempt to append and flush

    failure,phase,rejected

Rethrow the original exception with its original backtrace. If writing
the marker fails, report that secondary exception and its backtrace
through the externally sealed diagnostic stream before rethrowing the
original exception. Detailed diagnostics remain in private capture.
The marker may be absent after an early failure or an output error.

Reject any failure row, nonzero exit, missing or duplicate row,
unexpected field, truncated file, inconsistent metadata, malformed
number, failed diagnostic or absent terminal record. A successful
check file cannot substitute for a science file.

## Exact field positions

### meta, 19 fields

1 literal meta
2 verified staged source Git pin
3 uppercase vector contract SHA-256
4 Julia version, 1.11.7
5 FuzzifiED version, 2.0.1
6 literal stage check, 0.5, 1 or 2
7 N, integer 5
8 Ne, integer 5
9 h, literal 3.160
10 V0, literal 9.5
11 V1, literal 2.0
12 literal absolute_total
13 literal sum_mi_Di_over_sqrt10
14 literal half_beta
15 L, integer 1
16 M, integer 0
17 exchange parity, integer -1
18 inherited ED base Git pin
19 uppercase one-gap contract SHA-256

### assembly, 10 fields

1 literal assembly
2 complete fixed-number basis dimension n
3 vector sector dimension at M=0
4 independently counted vector sector dimension
5 maximum independent operator reconstruction discrepancy
6 maximum Hermiticity defect
7 maximum symmetry commutator defect
8 maximum pair-projector and Casimir defect
9 maximum ladder and exchange algebra defect
10 maximum sector basis defect

Require field 2 equal binomial(10,5), fields 3 and 4 equal and positive.
Require field 6 below 1e-10. Other defect fields must be below 1e-9.
All defects are nonnegative. Matrix norms are Frobenius norms.

### trial, 3 fields

1 literal trial
2 maximum component Gram and signed boundary discrepancy
3 maximum normalization, charge, angular momentum and sector discrepancy

Require field 2 below 1e-10 and field 3 below 1e-9.

### restriction, 7 fields

1 literal restriction
2 full-space intertwining residual leak
3 basis orthogonality defect ob
4 roundoff allowance gamma
5 full Hamiltonian Frobenius norm Mnorm
6 common absolute assembly allowance A
7 augmented restriction allowance Ar

Require leak below 1e-9, ob below 1e-10, gamma and Mnorm positive,
and Ar >= A >= 0.

### vector, 14 fields

1 literal vector
2 lowest absolute total energy E_infinity in the vector sector
3 complete vector sector dimension at M=0
4 lowest-cluster multiplicity at fixed M=0
5 lowest-cluster energy width
6 separation from the cluster to the next external level
7 full-space eigensystem residual
8 orthogonality defect
9 absolute asymptotic energy uncertainty u_infinity = eta
10 squared coherent trial support on the lowest cluster
11 estimated lower support endpoint
12 estimated upper support endpoint
13 support status
14 rotational count equal to three times field 4

Require field 3 equal assembly field 3.
Require integer multiplicity between one and the sector dimension.
Field 14 counts the rotational partners associated with the cluster.
It does not change the fixed-M energy or trial support.

Require residual below 1e-9 and orthogonality defect below 1e-10.
Require nonnegative width and eta, width <= 2 eta, and separation
strictly greater than 4 eta for resolved support.
Separation may be Inf only if multiplicity equals sector dimension.
Require 0 <= low <= high <= 1 and 0 <= weight <= 1+1e-9.
Allow the stated floating-point tolerance at the upper weight boundary.

Only supported permits acceptance. Preserve unresolved,
absent_or_unresolved and cluster_only verbatim. A cluster is not proof
of exact accidental degeneracy. Stop for independent review on any
status other than supported.

### finite, 9 fields

1 literal finite
2 total beta, matching the stage
3 theta = beta/2
4 absolute squared projected norm Z for the normalized coherent trial
5 finite absolute total energy E_beta
6 relative spectral versus direct vector discrepancy r
7 absolute finite energy uncertainty u_beta
8 absolute squared-norm uncertainty u_Z
9 normalized vector discrepancy delta

Require Z positive and normal, r below 1e-9, nonnegative uncertainties,
and nonnegative discrepancies. Require E_beta >= E_infinity minus the
sum of the two energy uncertainties.

Z is not divided by an additional partition function or energy shift.
All signed cross terms enter before normalization.

All numeric fields must be finite except the explicitly permitted
infinite separation. Counts are integers. Energies and their absolute
uncertainties use the original total-energy units.

## Numerical protection and error estimates

These are conditional Float64 estimates under stable dense kernels,
normal-range arithmetic, accurate assembly and first-order roundoff.
They are neither rigorous certificates nor statistical standard errors.
Independent reconstruction and symmetry checks address implementation
errors outside the roundoff model.

Let B be the complete selected orthonormal basis, H the unmodified full
Hamiltonian, and K the symmetric restriction of B†HB. Set

    gamma = 10 n eps(Float64)
    Mnorm = norm(H,F)
    A = norm(H-H†,F) + gamma (5h+6V0)
    leak = norm(HB-BK,F)
    ob = norm(B†B-I,F)
    Ar = A + leak + norm(B†HB-(B†HB)†,F)
         + max(1,Mnorm) (ob+gamma)

Five one-body flips and at most six opposite-flavor pairs give the
uncancelled assembly scale. The restriction allowance adds measured
basis and invariance defects.

For the complete reduced eigensystem e,V, lift U=BV and use

    residual = norm(HU-U diag(e),F)
    orth = norm(U†U-I,F)
    eta = residual + Ar + max(1,Mnorm) (orth+gamma)

The lowest cluster includes all levels within 2 eta of its first level.
The external separation is measured from its highest member.
For a resolved separation, with a the norm of the cluster overlap,

    da = orth + ob + 2 gamma + 2 eta/(separation-2 eta)
    weight = a²
    low = max(0,a-da)²
    high = min(1,a+da)²

An unresolved separation uses da=1 and status unresolved. Otherwise
a <= da gives absent_or_unresolved. A supported multi-level cluster
gives cluster_only. A supported isolated level gives supported.

Finite projection uses two complete reduced-sector paths

    w = U exp(-theta diag(e)) U† t
    d = B exp(-theta K) B† t
    Z = w†w
    E_beta = w†Hw / Z
    r = norm(w-d)/sqrt(Z)
    delta = norm(w/sqrt(Z)-d/norm(d))

The vector-sector minimum controls semigroup growth because both
evolution kernels operate only on the complete selected sector.
There is no scalar Hamiltonian diagonalization or global spectral input.
The restriction defect and trial projection defect are included in the
numerical allowance. The estimate assumes accurate identification of
the invariant subspace as checked by the angular momentum algebra.

    b = theta Ar + gamma max(1,theta Mnorm)
    G = exp(theta (eta-E_infinity)+b)
    tdef = norm(t-BB†t)
    c = b + 4 gamma + 2 ob + tdef
    relative = G c / norm(d)
    u_beta = Ar + 2 Mnorm (delta+2 relative) + 4 gamma Mnorm
    dw = norm(w-d) + G c
    u_Z = (2 sqrt(Z)+dw) dw + gamma Z

The exponential perturbation allowance follows the Hermitian
semigroup growth estimate. The extra products account for restriction
and lifting. Normalizing a perturbed vector can double its relative
error. The normalized Rayleigh quotient has discrepancy at most
2 Mnorm times the unit-vector distance. The final reduction term covers
matrix-vector, numerator, denominator and normalization arithmetic.
The two paths share the reduced Hamiltonian and may share eigensolver
machinery. Their discrepancy is a consistency diagnostic. The separate
roundoff allowance remains essential to the uncertainty estimate.

## Independent comparison

Use finite field 5 with field 7 for the matched continuous reference.
Use vector field 2 with field 9 for the asymptotic reference.
Use finite field 4 with field 8 for projected-norm diagnostics.
Use vector fields 4 and 10 through 14 for multiplicity and support.

Verify consistent asymptotic records, dimensions, conventions and pins
across separately locked stages. Never pool attempts or impute missing
fields. No reference record or state may enter the MC solver.

The separate comparator alone may combine these records with the
independently sealed, matching ground and scalar-odd records. Preserve
the shared ground contribution to both gaps and the ratio. Add absolute
ED error allowances conservatively. Require a denominator separated
from zero before evaluating a ratio. Keep equal-beta comparisons and
asymptotic comparisons separate.

No gap, ratio, conformal identification or release decision is produced
by this reference.
