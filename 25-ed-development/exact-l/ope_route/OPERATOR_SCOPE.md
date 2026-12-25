# N=10 existing-operator scope audit

The saved 18 blocks are the half-filled, two-segment `(sA,sB,L)` spaces with
`0≤sA≤sB≤2` and `0≤L≤2`. They contain 610 eigenvectors. An operator being
available in `FuzzifiED` does not establish that its matrix element is a CFT
OPE coefficient; a normalized local primary insertion and its SO(5)/SO(3)
Clebsch factors are also required.

| Definition in the frozen/September code | Connection within saved 18 blocks | This route |
| --- | --- | --- |
| September OPE's `GetDensityObs(N,4,Γ²)`, equal after the frozen flavor relabeling `(1,3)/(2,4)` to `GetDensityObs(N,2,I₂)_A − GetDensityObs(N,2,I₂)_B` | Preserves `(sA,sB)`; 84 allowed unique `(block pair, rank)` edges and 95,654 saved-state reduced matrix elements for ranks 0–4 | **Complete** density atlas; S, internal SO(5) 14 tensor T, and spacetime stress have independently checked paper normalization |
| The same Γ² density in newly computed `(sA,sB)=(1/2,1/2)`, weight-(1,1), `L=0,1` blocks | Rank 1 connects φ11 to J11; rank 0 connects φ11 to T11 | **Complete targeted extension**: φφJ matches old projected value; T11 is an independent redundant check of the SO(5) 14 tensor channel |
| Other four Γ-vector density components used in September's optional gradient candidate | Cross the two segments in the frozen `(1,3)/(2,4)` flavor grouping; they require additional half-integer/partner spaces | Not included in the original 18-block density atlas or calibrated here. The φφJ result below uses Γ² *within* the newly computed half-integer weight-(1,1) sector, so it does not require these four insertions. |
| A single `GetPairingObs`/`GetPairingMod` field `Δ` or `Δ†` | Changes total electron number by ±2; all saved states have `Ne=2N` | No within-18-block matrix elements |
| September K candidates `GetDensityObs†*GetDensityObs` and `GetPairingObs†*GetPairingObs`, each at rank 1 | Number conserving and potentially connect 4 allowed L edges per segment pair: 24 edges, 27,638 saved-state matrix entries **per candidate** | Not OPE primary insertions in existing code; the KK route owns their generator fit. A second raw atlas would require its two-body/two-segment operator decomposition and normalization verification. This route does not label K-generator amplitudes as OPE coefficients. Measured CPU/memory costs are not yet available. |
| Optional `Σ_a φ_a†∇²φ_a` K candidate (`include-gradient=false` in the validated September run) | SO(5) scalar but contains cross-segment Γ components; a compact two-segment decomposition and low-N equivalence are absent | Not an accepted K candidate or normalized OPE operator; no coefficient inferred |
| Frozen Hamiltonian `H` (`GetDenIntTerms`, `GetPairIntTerms`, density/pair couplings), Casimir `C₂`, angular momentum `L²` | Diagonal or symmetry-label operators in the converged eigenbasis | Their energies, `C₂`, and H/C₂ residuals are already output as labels/gates. They do not furnish new local-primary OPE channels. |
| Microscopic SO(5) singlet/tensor interpolating primaries for SSS, STT, TTT | No such calibrated local primary and 2-point normalization in the frozen runner or September OPE implementation | Unavailable as CFT OPE, even though the corresponding eigenstates may be present |

The September OPE scripts explicitly implement vector-density insertion only;
their four reported φφS/J/T/stress ratios and T′ extension all contract the
same Γ² density. Their own low-N source warns that SSS/STT/TTT require
additional microscopic singlet/tensor operators. `GetDensityMod` in the frozen
Hamiltonian is a CG interaction mode with rank-dependent factors and is not a
second paper-normalized OPE insertion.

Scope of the original atlas: **all channels accessible to the one existing,
paper-normalized local OPE insertion within the 18 originally stored blocks**.
The subsequent half-integer extension computed only the necessary extra
`(sA,sB)=(1/2,1/2), L=0,1` blocks, reusing the same Γ² density insertion to
obtain the old φφJ channel and a redundant φφT check. The original 84-edge
atlas remains unchanged. There is no claim that either result covers all formal
`FuzzifiED` operators or all SO(5) CFT three-point coefficients.
