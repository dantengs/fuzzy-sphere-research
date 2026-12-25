# ED-to-MPS/DMRG Transition

Read this reference when an ED representation or measured resource envelope
cannot reach the requested N and an MPS/DMRG or matrix-free backend is being
considered. Do not present an unvalidated prototype as a continuation of the
ED spectrum.

Applies U1, U8 and U10.

## Diagnose the actual limit

Record whether the blocker is:

- bit/configuration encoding;
- combinatorial Hilbert dimension;
- basis or sparse-operator materialization;
- dense retained-state matrices;
- per-thread scratch/reduction;
- source-target contraction memory;
- wall time or shared storage.

A model-specific bit ceiling is not universal. In the audited six-flavour
ordinary O(5) bitstring route, `6*N_orb <= 63` stops direct ED at N=10.
Four-flavour DQCP N=11 does not hit that encoding limit, but its half-filled
space is far beyond the current full-materialization architecture.

Before changing backend, consider non-materializing counters, matrix-free
operators, streamed contractions and physical-block decomposition. A new
backend is warranted when those do not meet the observable contract.

## Translate the model, not only H

Map:

- orbital ordering and fermion signs;
- particle number and every usable continuous/discrete symmetry;
- Hamiltonian term normalization and long-range structure;
- angular momentum and internal Casimir observables;
- parity/reflection semantics;
- source/target operators and OPE convention;
- state-selection and primary/descendant logic.

If the backend cannot conserve all ED QNs, document the merged sector and
request enough states to cover it. A penalty such as
(H_{var}=H+\kappa Q^2) requires a physical-energy subtraction and a
convergence audit in (kappa).

## Overlap-size validation

At one or more ED-accessible sizes:

1. match physical energies after any penalty subtraction;
2. compare particle/QN leakage and overlaps;
3. compare L2/internal-Casimir expectations and variances;
4. reproduce the required low-energy subspaces, not only the ground state;
5. compare selected operator matrix elements and OPE conventions;
6. vary bond dimension, sweeps, cutoff, noise schedule and initial states;
7. report energy variance/residual and entanglement diagnostics.

Excited-state penalty/projector methods may produce biased or nonorthogonal
states. Reorthogonalize and rediagonalize the converged subspace before
publishing a spectrum.

## Checkpoint and cache scope

Keep the MPS environment and lockfile separate from the ED environment. Cache
MPOs by model/term/symmetry/package identity. Save atomic sweep checkpoints
with completed sweep, bond dimension, cutoff, state/subspace identity and
energy diagnostics.

An MPS checkpoint is neither a full eigencache nor proof that the requested
excited subspace converged. Use the general artifact tiers in
[cache-and-recovery.md](cache-and-recovery.md).

## Production gates

- complete API smoke test at a tiny system;
- overlap-size ED agreement;
- penalty-parameter stability and vanishing leakage;
- bond-dimension/sweep convergence;
- repeated initial-state stability;
- excited-subspace rediagonalization;
- revalidated sector merge, generator/K2 and OPE routes;
- measured memory/time scaling beyond the overlap point.

If any gate fails, retain the prototype as a backend diagnostic and do not
append its rows to the ED finite-size trajectory.
