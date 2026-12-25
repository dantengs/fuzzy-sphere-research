# v0.3.0 small-system validation

## User amendment for the paper series (2026-12-22)

The following replaces the size order and the reference procedure for N=8,10,12
only. N=7 has passed. Independent sizes may now run in parallel. No ED rerun.
Never read an output to choose any parameter. A failure blocks acceptance, leaves
the point on record and stops affected work. An unrelated size can keep running.
N08-01 retains the original DMRG freeze
`e9b81350c902d215611a1c207ce8d1b6eda885025af4869e94f08380a9cf9774`.
Apply the separate amendment only to archive ingestion and release. Keep both
digests, including both comparator versions, in the receipt. The original
predictions, seeds, labels, residual, drift, restart and accuracy gates stand.

Before release use only the published couplings. After four predictions are
sealed at one size, stage only its Table VI row, original spectrum and parity
from doi:10.5281/zenodo.24073249, release v1.0.0. See paper_reference.py for
fixed SHA-256 pins, labels, ordering and validation. The reference is a
historical selected-block spectrum, not a new 24+1-root calculation or global
rank proof. Check exact L blocks, stored H, C2 and PH residuals below 1e-8.
No numeric reference L² residual was published. Check g exactly and the table
normalization within 1e-12. No calibration from ED in the prediction. Approve
and reveal each size separately, with no back-propagation into another size.

For N=10 and 12 use the v0.2.0 M schedules through M=6000, twelve sweeps
per M and the two additional zero-noise sweeps. Use 16 and 32 physical cores
respectively. The N=7 thread benchmark is public. The N=12 choice tests larger
blocks and is not an established optimum. Retain uninterrupted and restart
roles. Seal all final MPS checkpoints and physical measurements before
independent verification. The N<=8 Fock enumerator is prohibited for larger
N. A verification_pending result cannot pass or be released as accepted.
Before opening large checkpoints freeze the verifier, require agreement
with full-vector checks on released small systems and independent review.
Retain full per-state residual tests, including parity. Missing checks mean
unresolved. Do not substitute local residuals or inferred labels.

## Original protocol (preserved for earlier freezes)

One fresh, preselected positive coupling per trial. Only start at N=4. Nothing larger
until an independently reviewed, revealed comparison passes all tests at the previous size.
Keep historical points and all technical, failed and exploratory trials separate.
No parameter search. Use the frozen JSON, source, seed (+1 for current), dimensions,
even sweeps and one final two-sweep zero-noise check. No adaptive stopping or best-of.
Each primary has one mandatory fresh-process restart from its first stage, never a substitute.

Freeze the git revision, sources, config, protocol, comparison and runtime hashes before
submission. On research-cluster use one private working directory per trial. Only inspect
scheduler status, process exit, file existence, job names and seal metadata. Never read
physics logs before release. Each role has its own scratch and output. All four DMRG
seals precede a single Julia reference using only N and g. Review code, receipts and
chronology independently before creating review and releasing all results together once.
A seal restricts accidental access by the same account, not a privilege boundary.

On technical failure stop affected jobs, preserve files and register the failure. Only
inspect sanitized exception types and stack locations while blind. If necessary restart
with a new freeze after a code-only fix, retaining the original point only while unseen.
Any physical failure blocks expansion. Once unblinded a rerun is diagnostic only.
A changed method requires a fresh sample and a new freeze.

After the sealed N05-01 failure, the KeepOne revision restarts at N=4 with new
seeds and g=0.957361 for N=4, 5, 6 in that order. No earlier result is replaced.
KeepOne protects the leading state of each reachable symmetry block in addition
to the nominal M. Record actual dimensions and right-block counts at every stage.
The N04-02 and N05-01 sample at g=0.946173 is reserved for open diagnostics.

The next gate is N=7 only, g=0.957361, seed 1270702. Use four physical cores
and 16 GiB per prediction or reference. The Fock basis is joined from its two
halves. No reference call is used for this basis. The Julia reference uses the
physical Hamiltonian with a fixed 24+1 low-state window in the two selected
sectors, checks the minimum in all other sectors and excludes the final energy
cluster in a partial spectrum. Missing labels, loss of rank, noninvariance
or failed residuals block expansion. Retain the previous acceptance thresholds.

The next series uses only the g field of the existing Tcc ED coupling table
as specified by the user. N=8 uses 0.8903705662882018, N=10 uses 0.9437,
N=12 uses 1.0092383457693275. These are historical points. Do not include
historical result files in either calculation. The blind comparison covers
new independent predictions and new independent references, not discovery
of the coupling. During coupling extraction, some old N=12 ground-state
diagnostics were also visible. They are excluded from design and scoring.
No target energy or dimension from that file is used. Keep this series
separate from the fixed-g N=4 through N=7 tests.

Freeze only N=8 at this stage. Apply all previous quantitative gates, including
the full physical residuals and the 24+1 reference window. The four predictions
use eight physical cores each, 64 GiB, a four-hour Slurm allocation and the
existing two-stage plus two-sweep schedule. The reference uses eight cores
and 64 GiB. The 8-thread, 16-vector setting was selected in the released N=7
performance study. Collect per-stage high water marks, 20 ms process RSS
samples and native block2 timing and memory statistics. Compare elapsed
scan time, peak resident memory during scans and verification time separately.
No energy-dependent adaptation, external states or soft-limit acceptance.
Wait for approval of the sealed comparison and passage of every gate before
starting N=10. The same rule applies before N=12.

The frozen comparator is normative. In particular require all three energies and the
current-normalized dimension within 1e-8 of independent FuzzifiED, restart energies
within 1e-8 of uninterrupted results, last-stage drift <=1e-9, full per-state residuals
<=1e-6, Gram and label errors <=1e-7, vacuum-relative PH positive, both roots separated
from nonscalar/nonsinglet competitors, and no Davidson soft-limit hits. No ED input to
DMRG. Report process peak RSS and wall times independently of block2 subarray sizes.

For the contact interaction, the spin-coherent orbital resolution of the maximal pair
angular momentum projector has factor 2N-1. A normalized local orbital has minimum
energies 0, 0, 2-2g, 6-g, 12-2g at occupancies 0 through 4 for g>=0. These are bounded
below by (2-2g)(n-1) for g<=1 and by 2-2g otherwise. The mean occupancy is two at
half filling. Thus B=(2N-1)(2-2g) bounds H below. In the even particle sector any
nonzero integer angular momentum or nontrivial tensor SO(5) irrep costs at least twice
the smaller penalty. Comparing that floor to the maximum auxiliary Ritz value excludes
such competitors from the first two exact roots. This cannot distinguish scalar PH
or ordering within the singlets. The separate phase and reference checks remain required.
