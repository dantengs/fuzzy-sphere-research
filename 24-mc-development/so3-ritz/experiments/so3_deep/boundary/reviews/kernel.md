# Boundary kernel source review

**Verdict: READY for staged blind validation.** No release-blocking mathematical or C++ implementation defect identified for the declared \(3\le N\le12\) range. Scientific release remains unverified.

### Source review

| Area | Finding |
|---|---|
| Spatial symmetry | Pass. Both excitation masks preserve orbital angular momentum. The single central trace reconstruction is justified. `orbit.cpp:117–140`, `boundary.cpp:171–195` |
| SO(5) | Pass. The split preserves the required Spin(4) stabilizer. The beta integral, fermionic signs and J factor match the original kernel. `boundary.cpp:121–137`, `orbit.cpp:353–375` |
| Hermiticity and coefficients | Pass. The inverse transfer is the adjoint of the original raising term, with the correct negative coefficient and CAR ordering. `boundary.cpp:60–90`, `orbit.cpp:186–199` |
| Full support | Pass. The complete cap+2 shell is enumerated, including zero-amplitude configurations. Cap+4 matrix elements are evaluated on demand. No further shell is needed for the third moment. `boundary.cpp:38–118,140–155,179–195` |
| Hashing and bounds | Pass. Exact group keys resolve collisions. The nine-address bound, template widths, bit shifts and output sizes are consistent. `boundary.cpp:73–80,105–115,236–261` |
| Build | Appropriate precision flags and duplicate-build comparison. Confirm POPCNT availability on compute nodes. `build.py:17–19,39–68` |

### Release gates and bypass risks

- **Coefficient provenance is critical.** `boundary.cpp:32–36,236–244` accepts arbitrary finite coefficients. Independently regenerate the frozen canonical Ritz coefficients, including their low parts. A null-space addition can preserve the original projected state while changing I and O separately.
- **Check unsymmetrized matrices.** Require \(G_{\mathrm{old},I+O}=BC\), \(B_{\mathrm{old},I+O}=KC\), and \(G_{I+O,I+O}=C^\dagger KC\), alongside independent explicit comparisons. Both trace legs share implementation logic.
- **Resource risk.** `boundary.cpp:97–117,126–136` uses quadratic work within each occupation group and substantial simultaneous storage. Verify peak memory and runtime before expansion.

No hardcoded outcomes, reference-data access or apparent result-selection shortcut was found.

**Scope:** Blind static source review only. Branch verification relied on the dispatcher because Git access was restricted. No compilation, numerical execution, data inspection, raw-outcome verification or file changes occurred.

The worker checks POPCNT and binds both input hashes. The comparison must verify the actual parent coefficients including the null space and test the raw cross blocks before any symmetrization.
