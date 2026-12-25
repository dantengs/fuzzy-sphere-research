# N=11 Γ² density matrix-element atlas

This route reads the accepted N=11, g=0.9753477137817606 eigensystem
from the frozen Zhou_v0.0.3-freeze computation. It does not assemble the
Hamiltonian or solve another spectrum.

The local SO(5) vector component Γ² is represented in the frozen
two-segment flavor basis by the density difference n_A-n_B. It is scalar
within each segment SU(2), so it preserves (s_A,s_B). For a spatial
spherical-tensor component of rank r, the Wigner–Eckart triangle condition
allows |L_i-L_f|≤r≤L_i+L_f. Each saved block has L=0,1,2, so only
r=0,...,4 can connect the saved states. Each of the six segment pairs
has 14 allowed (r,L_i,L_f) edges, giving **84** edges. The accepted
checkpoint has 739 saved states, yielding **141,114** ordered saved-state
pairs on those edges.

For each source state, the extractor applies the composite operator as
w=O_r|ψ_i⟩ and records ⟨ψ_f|w⟩. It keeps only the three eigensystem blocks
of one segment pair in memory and never materializes a D_f×D_i operator
matrix. Each edge CSV is published atomically and has an SHA-256 sidecar;
the six pair jobs can restart without recalculating verified edges.
Equal-segment pairs also record exchange-parity expectations. Mixed parity
states are retained, and the selection-rule audit applies only to states
with certified parity.

The output is a finite-size **reduced matrix-element directory**, not 141,114
CFT OPE coefficients. Primary-state identification, two-point
normalization, and SO(5)/spatial Clebsch factors are needed before any row
can be interpreted as a finite-size OPE estimate. The independent
φφS/T_internal/stress N=11 measurements supply three numerical anchor checks.

## Inputs and acceptance

- Frozen code tag: Zhou_v0.0.3-freeze,
  commit 541543104f00677adcaebbd1adfd61806df92130.
- Read-only checkpoint root:
  /nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40.
- Isolated output root:
  /nfs/work/researcher/ZhouOPE_N11FullAtlas_20260924.
- Frozen spectrum TSV SHA-256:
  11a66591e78fd557a48d4892784ce1afb02f7019ab753449226328dab5b8f70b.
- Every eigensystem SHA, index identity, exact dimension, state count, norm,
  H/C₂ residual, and model g are checked before operator action.
- The final audit checks every row against the frozen spectrum and payload
  receipt, each edge's SHA, coverage, L_i=L_f Hermiticity, certified
  segment-parity selection, and the three independent N=11 density anchors.

The first pair is (s_A,s_B)=(1,1), whose L=2 block has the largest
dimension 17,155,256. Run this pair alone to measure peak resident memory
before concurrent pairs are considered. The Slurm file defaults to this pair
and can be reused for the other five pairs after the memory receipt passes.

The six-pair calculation and row-level audit are complete. See
REPORT_N11_FULL_ATLAS.md and the local
results/n11_density_reduced_atlas_pre_normalization.summary.json
for the formal finite-size directory's numerical gates and file hashes.
The separately retained n11_density_reduced_atlas.csv adds only two
normalization display columns.
