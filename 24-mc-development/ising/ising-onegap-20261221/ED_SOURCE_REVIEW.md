# Independent ED source review

**CLEAN at intake.** No relevant outcomes, errors, trends or review conclusions in the initial context or automatic inputs. Static inspection only, with no memory lookup, delegation, MC implementation, historical results, author handoff or scientific execution. Applied the scientific-computing-development blind-validation guidance. 尚未进行真实数据核验。

**Review ready for check only.** No demonstrated source defect blocking that step. Actual support, spectral resolution, native assembly and runtime success remain unverified. No physical pilot, production grid or escalation authorized.

## Verified identity

Worktree E:/research/DQCP_PQMC/.worktrees/ising-onegap-fuzzified, branch codex/ising-onegap-fuzzified, HEAD 0f02ab686aa56bfeb524eeb5f88b6025b29b9630. Reviewed Git objects under experiments/ising_fuzzified_benchmark directly.

- onegap.jl blob 6f047f5f76935ae6c70af052e4fb82e68f060e13
- model.jl blob cb469420da4e0118da5c50408a595e192c115a26
- Standalone ONEGAP_CONTRACT.md SHA-256 a44f2d47d6242fb23070f7e46e8e5bf1a17552641e7c59b4b43cce2a8c47327a matches onegap.jl:86 ignoring hex case. Its blob f4fa720575f2c52e7100b269a831d451c247b6cc matches the contract entry at 81914bfcc28ccdbcb91bacfb6e97b0a93ac26181.
- Julia 1.11.7 per runtime notes. project-r4 Manifest pins FuzzifiED 2.0.1, UUID b45b6d2d-92f2-400f-a7df-d2d897927e5f, tree c2b1d1622d0b8d9d652a19cf19b341de4e673385. Inspected depot-r4/packages/FuzzifiED/Ikpxj Julia interfaces and package metadata. Package references below are relative to its src directory. No binary validation.

## Findings

**High impact if assembly differs | missing numerical validation.** model.jl:12-29 checks every fixed-sum block against normalized y and (2i−q)y outer products, skipping the zero antisymmetric vector. models/opterms.jl:17-39,61-94 uses J=4,3 and incoming order (m4,m3). The two projectors select up creation, down creation, down annihilation, up annihilation once. The Wigner factors give the ordered projectors with matching pair phases. No half, offset or background. The off-diagonal polarization has unit entries (models/opterms.jl:194-206), multiplied by −h.

onegap.jl:5-31,102-103 checks the all-up diagonal zero and first flip X=1, H=−h. Moving down from 0 to 1 exchanges the occupied pair (down 0, up 1) into (up 0, down 1). Annihilating up 1 first crosses down 0 once. The resulting element is −(V0−V1)/2, as tested. These entries discriminate an offset, field sign and exchange sign or scale. They do not independently reconstruct every native matrix element.

**High impact for target identity | missing numerical validation.** onegap.jl:5-22,29-39,116-121 uses the complete fixed-number space for the global minimum, including competing symmetries. core/basis.jl:93-100 gives unit phases. Swapping adjacent flavor bits adds one minus per double occupation with vacuum fixed. F is checked as a Hermitian involution. models/opterms.jl:219-233 implements Lz²−Lz+L+L−. Positivity makes the kernel of L²+I+F precisely the odd singlets. The spectral cut, commutators, orthogonality and both kernel residuals check this construction. The projected minimum is taken over the entire selected basis, independently of trial overlap.

**High impact for asymptotics | missing numerical validation.** model.jl:31-50 and onegap.jl:62-66 assign D amplitude 2^(−5/2) to each singly occupied mask. Replacing factor i in place multiplies it by the sign of that bit. Column two sums these signs divided by √5 without reordering. For A equal to exp(−βH) or H exp(−βH), the odd quadratic form is Σij ⟨Di|A|Dj⟩/5. All five diagonal and twenty off-diagonal terms survive expansion before division. Trial Gram, L², exchange and X checks establish trial properties only. Neither trial is guaranteed to reach its target by those checks.

onegap.jl:42-59,111-131 measures squared projection of D onto the global lowest cluster and of the coherent odd trial onto the odd lowest cluster. Full-space residual and orthogonality tests precede clustering. Separation ≤4η, amplitude ≤da and supported multi-level clusters yield unresolved, absent_or_unresolved and cluster_only respectively in priority order. None allows complete. The combined absence flag cannot prove exact zero. A resolved singleton with amplitude above its estimated uncertainty is required on each side for interpreting the large-β limits. Multiplicity counts levels within 2η and does not establish exact degeneracy.

**Medium | conditional risk of overstating precision.** onegap.jl:46-59,112-114,123-128 reports Frobenius residuals, orthogonality, a roundoff allowance, separation and squared amplitude ranges. η, da and the summed gap scale are numerical resolution estimates. They do not enclose all assembly, sector selection and floating-point errors rigorously. Ordering tolerates a negative difference within the summed scale. Completion alone does not establish a strictly positive resolved gap.

onegap.jl:69-83,126-128 propagates both columns with the full spectrum for θ=β/2. It returns absolute squared norms, total Rayleigh energies and odd minus even at equal total β. No time step enters. The independent matrix exponential uses the same H. Its relative vector discrepancy r checks propagation consistency, with finite energy and normal positive metric required. No explicit finite energy or gap uncertainty is emitted. For reporting, the two computed vectors imply relative norm-squared disagreement at most 2r+r² and Rayleigh disagreement at most 4‖H‖₂r in exact arithmetic by normalizing both vectors and using the triangle inequality. Sum column scales for a gap comparison. These describe method disagreement only. Keep projection bias separate from numerical resolution.

**High | conditional risk of accepting partial output.** onegap.jl:87-109,111-139 validates a hash format only and prints a constant contract digest. Independently verify the snapshot and arguments. Import, argument, directory, opening and metadata failures can precede the catch. Interrupted writes may leave no failure row. Global, odd, gap and finite rows may precede a support failure. Caught failures rethrow. A marker may precede close or job failure. Require successful job and process, matching metadata, complete ordered stage-specific rows, no failure or trailing partial data and the correct terminal marker. Reject and retain every other attempt including missing output. For check require meta, assembly, check/pass only. For any separately authorized reference require meta, assembly, global and odd both supported, gap, finite at the requested β and complete. Never infer support from check/pass or presence of energies.

## Sole next step

Root may submit one minimal allocated epyc9755 invocation of onegap.jl with three positional arguments in order, a fresh output directory under an existing parent, the full reviewed lowercase commit and literal check. Use the specified offline Julia project/depot, disabled compiled modules and single thread. Seal stdout, stderr, exceptions and reference.csv. Apply the acceptance rule above inside isolation.

Static CLI and method signatures appear compatible (model.jl:1-5, onegap.jl:2,5-11,87-100,139, core/confs.jl:48,151-155, core/operator.jl:46, core/opmat.jl:44,73,91-95, core/param.jl:7). This single check exercises imports, native assembly, signed entries, symmetries, nonempty sector and coherent trial constraints. It returns before lowest or projected. Stop for stage review even on success.
