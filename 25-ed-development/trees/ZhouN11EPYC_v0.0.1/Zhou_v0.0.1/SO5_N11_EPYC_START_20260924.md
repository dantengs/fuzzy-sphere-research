# N=11 SO(5) EPYC9755 cross-hardware start

This independent route uses the immutable `Zhou_v0.0.3-freeze` source at
commit `541543104f00677adcaebbd1adfd61806df92130`, branch
`codex/zhou-n11-epyc`, and remote run directory
`/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_20260924`. The FuzzifiED
composite-operator and restartable physics runner SHA-256 values are
`192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`
and `83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf`.
The exact N=10-validated EPYC 64-core launcher is also hash checked.

cluster-example Slurm Job **2920** runs on the otherwise idle
`example-node-384-4`. Its `AllocTRES` receipt is
`cpu=512,mem=376000M,node=1`; `--exclusive --mem=0` reserve the entire
node. The launcher confirms 64 distinct physical cores, balanced 32 on
each socket, out of 256 available physical cores. Julia has 64 threads;
OpenBLAS has one thread. No N=10, OPE, KK, or Xeon N=11 job shares this node.

The job computes only `g=0.9437`, with 32 requested states, for the
three physical anchor blocks `(sA,sB,L)=(0,0,0),(0,0,2),(0,1,1)`.
Their independently counted dimensions are 1,280,172, 6,235,308, and
6,295,212. The restartable runner writes atomic, SHA-256 protected segment,
eigensystem, and H/C2 result checkpoints to
`checkpoints/n11_g0p9437_k32/`. It records stage wall times and process
high-water memory. The post-run auditor requires each block's exact
dimension, at least 32 actual returned states, H/C2 residuals below 1e-6,
the correct Casimir target, and a closed energy window; its resource gate
requires the process high-water mark below 300 million KiB. The audit JSON
is saved under `results/anchor-audit-2920.json` if the calculation succeeds.

The independent Xeon route currently uses Jobs 2878→2881 on
`example-node-1536-0`. When both three-anchor results are available, compare
E0, EJ, ET, Casimir labels, H/C2 residuals, returned counts, and the
paper objective `F(g)=2*(ET-E0)/(EJ-E0)-3` between machines. Compare stage
times and maximum RSS for the same three-block workload. The EPYC segment
checkpoint can support an eventual tuned-g full-spectrum run on EPYC because
its metadata does not bind g; that decision follows the validated g scan.
No N=11 full 18-block run has been submitted at the initial coupling.

Job 2920 started with `PHYSICAL_AFFINITY logical_before=512
physical_available=256 physical_after=64 sockets={0:32,1:32}`. Its first
completed stages were model setup 2.486578 s, segment basis construction
257.435438 s (process HWM 32,256,940 KiB), atomic segment checkpoint write
79.637229 s, and `(0,0)` H segment-operator construction 387.939665 s.
The corresponding Xeon ground job needed 222.259298 s to build segment
spaces and 705.069763 s for the same H operator stage. This is an early
stage comparison only; both jobs still need matching completed three-block
outputs for a whole-workload timing and physical comparison. The segment
checkpoint was saved before the `(0,0)` C2 operators were constructed.

The EPYC `(0,0)` C2 segment operators subsequently completed in
580.818491 s (Xeon: 1061.063748 s). The E0 eigensolve took 43.079180 s
(Xeon: 48.404633 s). The checksum-verified EPYC ground result has exact
D=1,280,172 and 32 returned states. Its E0 is `14.852515804595507`,
only about `2e-15` above the independent Xeon value
`14.852515804595505`. The EPYC target has
`C2=-2.0892157615518776e-15`, `rH=7.9571166067314309e-14`, and
`rC=1.0357644623031324e-13`. Its full window has maximal
`rH=8.567169624899865e-9`, `rC=2.0346714374170754e-8`, and a closed
terminal gap `0.08614480396598623`. Job 2920 has moved to the T-block
eigensolve at D=6,235,308.

The EPYC T-block eigensolve finished in 385.981008 s and returned exactly
32 states, while the independent Xeon solve returned 36; both windows have
closed terminal gaps. The EPYC T checkpoint's SHA-256 and exact dimension
6,235,308 passed direct inspection. Its gap is `0.0384517926566339`, above
`2.3913212108692153e-7`, with maximal window residuals
`rH=4.268891255209382e-9` and `rC=6.109206942921464e-9`. The lowest
C2=0 stress candidate has `ET=19.526026800553058`,
`C2=-2.930881205882532e-15`, `rH=8.549089287197597e-14`, and
`rC=1.6788790733282583e-13`. The ET difference from Xeon is about
`4.7e-14`. Job 2920 has proceeded to `(0,1)` H segment operators for J;
EJ and F(g) remained pending at that stage.

Job 2920 completed with Slurm `JobState=COMPLETED`, `ExitCode=0:0`, and
runtime 1:04:46. GNU time measured 1:04:44 wall and process MaxRSS
51,359,600 KiB (48.98 GiB). Its final `results/anchor-audit-2920.json`
accepted all three exact block dimensions, actual returned counts, H/C2
residuals, and closed energy boundaries. The J-block eigensolve took
379.568138 s and returned 35 states for 32 requested at D=6,295,212.
Its terminal gap `0.015665223312147702` exceeds
`2.4330614022685263e-7`, while maximal window residuals are
`rH=7.774149356811838e-9` and `rC=1.0869443916234892e-8`.
The lowest C2=3 current candidate has `EJ=17.960099208846668`,
`C2=2.999999999999993`, `rH=7.588563820792417e-14`, and
`rC=9.327004109805862e-14`. EJ differs from Xeon by about `3.2e-14`.

Together with EPYC E0 and ET, the physical seed objective is
`F(0.9437)=+0.007810499672645133`; independently on Xeon it is
`+0.007810499672705085`, a difference of about `6e-14`. The number of
extra eigenpairs at the solved-window edge differed between EPYC and Xeon,
but every corresponding target passed its Casimir/residual check and both
machines' windows closed. Combined Xeon Jobs 2867+2878 took about
2:01:14 and rebuilt the `(0,0)` segment operators when the second job
started, so the total is not a matched one-job speed benchmark. Matched
`(0,0)` H/C2 construction stages were EPYC 387.939665/580.818491 s and
Xeon 705.069763/1061.063748 s.

## Tuned-g production staging

The separate directory
`/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924` was staged
without submitting the full 18-block Slurm script while g* was unknown.
Its Julia gate only
accept a completed, hash-bound N=11 paper-stress scan point with
`|F(g*)| <= 1e-4`, the exact three anchor dimensions, resolved H/C2
eigenstates and energy-window boundaries, and a separate hashed branch
continuity receipt. The gate also rejects a low-overlap warning on the
selected point. The approval file was written only after the evidence below
passed.

The production script allocates the whole EPYC9755 node with
`--exclusive --mem=0`, balances 64 physical Julia threads 32/32 between
sockets, and uses the identical frozen runner and source hashes. It copies
the g-independent segment-space checkpoint from Job 2920 into a fresh
`n11_gstar_k40` directory through a temporary staging directory, checking
the stored SHA-256 before and after the copy. It never overwrites the
`g=0.9437` anchor results. Forty requested states per block provide margin
for an SO(5) multiplet at the energy-window edge while meeting the minimum
32-state requirement. Per-block eigensystem and result checkpoints remain
atomic and individually resumable after an interruption.

After all 18 blocks, `audit_so5_n11_full.py` checks every dimension against
the frozen independent N=11 count table, at least 40 returned states in
every block, H/C2 residuals below 1e-6, closed terminal energy windows,
the ground's global minimum among the 18 saved blocks, and
`|F(g*)| <= 1e-4`. Its process-memory gate is 330 million KiB below the
Slurm node allocation. The staged Bash, Python, and Julia files passed
syntax checks on cluster-example. Forty states are a numerical-window choice,
not proof that every possible SO(5) channel has been found. The audit
reports the observed C2 labels and lowest level in every solved block.

## Approved g* and production jobs

The frozen affine scan Job 2881 bracketed the physical root with opposite
signs `F(0.9437)=+0.007810499672650462` and
`F(0.98)=-0.0011090337895547364`; all three target branches had adjacent
overlap above 0.99988. A quadratic interpolation proposed
`g*=0.9753477137817606`. An attempted cross-runner vector reference in
Job 2943 failed a deliberate basis-consistency gate before a new point
was calculated, so its vectors were never used as affine-scan overlap
evidence.

The same-affine-process recovery Job 2944 used a fresh point cache,
recomputed `g=0.98`, and evaluated g* as the next point. Its reference
F differed from the original seed by only `2.66e-15`. At g*, it found
`F=+2.4146759107779303e-6`, `E0=13.907015245143048`,
`EJ=17.094447525264336`, and `ET=18.688167513632951`. The three blocks
returned `(16,18,17)` states for 16 requested, all terminal windows
closed (minimum gap `0.0604330683`), maximal target H/C2 residuals were
`5.25247593e-15`/`1.61072364e-13`, maximal all-window C2 residual was
`3.09087368e-10`, and maximal terminal H residual `3.89212049e-11`.
The minimum same-basis target overlap from `g=0.98` was `0.999998938`.
Job 2944 exited 0 in 1:31:17 with process MaxRSS 67,567,068 KiB.

The complete scan output SHA-256 is
`ad15d084392f8de53fbdc3a6e707fc18d0242dc59e850e43b726e1d47f59d97f`.
`results/gstar_approval_20260924/continuity_evidence.md` records the
separate scientific decision, and `approved_gstar.toml` binds its hash
`42487faeaec635af4c94d173f8817e035023115a50049ee2d815a1865cf52f35`
to that scan hash. The remote g* verifier returned
`0.97534771378176055` only after reading both unchanged files.

The first full-spectrum submission, Job 2945, exited at its read-only
source guard before any checkpoint or spectrum work because the Slurm
script misspelled the upstream archive filename. A subsequent login-node
dry-run found that the segment receipt contains a raw SHA-256 digest
rather than `sha256sum -c` format. Both preflight issues were corrected.
The entire source/approval/dimension/segment SHA gate then passed in
read-only `ZHOU_DRY_RUN=1` mode, confirming the exact upstream archive
SHA `f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8`,
approval SHA `761b6e6f5bbcf94f3aaf1837b62d846143bc7a4a4007bccd5d5da3d43305090e`,
and intact 4,569,047,571-byte segment payload. The dry-run wrote no
checkpoint files.

Corrected Job **2946** is running exclusively on `example-node-384-4` with
`AllocTRES=cpu=512,mem=376000M,node=1` and a four-day limit. It has
locked the approved g* SHA in a new `n11_gstar_k40` checkpoint directory
and is copying/checking the segment checkpoint before Julia starts.
Job 2945's failed preflight receipts were retained. No `g=0.9437` seed
results were overwritten.

The first production block `(sA,sB,L)=(0,0,0)` has an atomic H/C2 result
checkpoint and matching eigensystem SHA receipt. It has exact D=1,280,172
and 41 returned states for 40 requested. The terminal gap is
`0.048123882510655136`, above `2.5291907909820427e-7`; maximal window
residuals are `rH=9.301515406600662e-9` and
`rC=3.2678609733988912e-8`. The lowest C2=0 candidate has
`E0=13.907015245143073`, `rH=1.1028661782792214e-13`, and
`rC=1.0303016570396917e-13`, agreeing with the g* scan E0 to about
`2.5e-14`. The `(0,0)` H/C2 segment stages took 389.149281/576.394189 s,
and the ground eigensolve 55.018829 s. At this point the process stage
HWM was 29,725,204 KiB, while Slurm batch MaxRSS was 39,287,912 K.
Job 2946 proceeded to `(0,0,L=1)` at D=3,785,172; the full 18-block
audit remains pending.

### Memory forecast before the largest block

At four verified blocks, Job 2946's Slurm MaxRSS was 66,296,704 KiB
(63.23 GiB), whereas the Julia process's stage HWM was 52,166,336 KiB
(49.75 GiB) after the `(0,1)` C2 segment-operator pair. These are
different accounting scopes. The largest `(1,1,L=2)` block has
D=17,155,256 and has **not** run yet. On the same EPYC machine, the
completed N=10 18-block k32 job had MaxRSS 12,494,552 KiB and largest
D=1,934,848. Scaling that observed memory by the largest-D ratio 8.87
and the k40/k32 vector ratio 1.25 gives a rough 132 GiB, not a measured
N=11 peak. A separate extrapolation from N=11 pair `(0,0)` to `(0,1)`
Julia HWM (29.7 to 52.2 million KiB) and the segment-dimension products
suggests about 120–140 GiB once the `(1,1)` pair and largest eigenvectors
are included. The working central forecast is 130–160 GiB, with a wide
100–220 GiB uncertainty range due to row intermediates and retained Julia
allocations. A live MaxRSS above 200 GiB triggers stage-specific review;
approaching 300 GiB triggers an explicit headroom assessment against the
376,000 MiB Slurm node allocation before further expensive stages. This
forecast must be replaced by the actual `(1,1,L=2)` HWM when it finishes.

**Final superseding result:** Job 2946 completed 18/18 blocks and 739
saved states at g*. Its independently verified process peak was
79,361,500 KiB (75.685 GiB), attained during `(1,2)` H segment-operator
construction. The largest `(1,1,L=2)` block's own HWM was
60,879,996 KiB (58.06 GiB). The earlier 130–160 GiB forecast was
conservative. Full physics, block-by-block acceptance, and archived
SHA receipts are in `SO5_N11_GSTAR_FULL_2946.md` and
`results/n11_epyc_gstar_2946/`.
