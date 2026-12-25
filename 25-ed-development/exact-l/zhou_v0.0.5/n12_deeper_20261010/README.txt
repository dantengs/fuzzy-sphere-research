N12 k40 spectrum and higher OPE — verified Zhou v0.0.5

User authorization: submit more N12 spectra and OPE to the1.5TB machine using the old version.
No N11 CPU candidate or v0.0.6 implementation is used.

N=12, g=1.0092383457693275. Original basis is hash-bound and reused without metadata rewriting.
The unchanged run_tuned_spectrum.jl requests at least40 states for each of seven blocks:
  pair00 L=0,1,2,3; pair01 L=0,1,2.
Its existing terminal-cluster retry policy permits requests44/48; actual returned counts are recorded.
The two pair producers run on separate48-physical-core sockets, as in the accepted v005 pipeline.
All eigensystems are newly calculated in this output root. No historical k24 eigenvector is relabelled.

The new-gauge downstream chain is:
  index/result/source audit → original prefix10 target audit → fresh calibration and KK/main OPE
  → current-sector KK → independent verifier → shared-SG full-saved scalar KK/Gamma0
  → rank2 phi-to-spin2 singlet amplitudes → independent full-matrix replay and coverage/count report.
The full-window extension uses all saved L0/L1 source states; the calibration mainpost retains its
original first10-plus-boundary-cluster policy. Higher spin2 primary identification remains incomplete
where full lowering columns have not been measured. Zero OPE values and unresolved top-window
states remain explicit. This is not a promise of three new conformal primaries in every channel.

CPU policies:
  spectrum: Julia48 per pair, build native8/BLAS24; old action16/32 choices retained.
  serial postprocess/extension: Julia96, actions64, build native4/BLAS32 (verified Xeon v005 policy).
Only sequential stages change process-global BLAS settings.

Slurm: long, example-node-1536-0, exclusive,96 physical CPUs,1450GiB,7days maximum.
Monitor: sampled process-tree RSS guard1350GiB,5s process telemetry,30s Slurm telemetry,
96-core utilization denominator. Old full-k24 run had sampled aggregate peak434.59GiB;
this is context, not a prediction for the new k40 peak. At least500GiB free storage is required.

Local actual N6 k40 fresh spectrum/postprocess tests and reviewer receipt gate submission.
The allocated job repeats fresh N6 k40 checks on Linux before any large N12 solve.
Completed and failed outputs remain in the independent new root:
  /nfs/work/researcher/Zhou005_N12Deeper_20261010
Final job ID/status is in receipts. No recurrent chat monitor is created.
