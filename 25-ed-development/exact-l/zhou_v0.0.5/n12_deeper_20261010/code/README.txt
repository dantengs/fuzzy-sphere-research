N12 deeper k40 OPE: verified v005 reuse, no new physical adapter

candidate_extended_ope.jl is byte-identical to the verified SG-sharing v005 file
SHA 47451eaebf2d7aac17566de2712df9743a2aa969c13415fc7b9fa66e2b7ecf50.
candidate_verify_extended.py is byte-identical to its independent verifier
SHA 8902940abbcdcede264a7808afbb6e41b59d91084647f446ca2216a9b00ffad1.
No N11 candidate, solver change, model change or new CG normalization is used.

Use a freshly solved, complete seven-block k40 spectrum from the original
run_tuned_spectrum.jl. All seven blocks belong to the same actual new run.meta.
The old original basis may be hash-bound/imported; no old eigenvector, edge,
calibration or Q is imported. The new post root is computed from the new gauge.

Required reference layout:
  REFERENCE_CODE/tuned_postprocess.jl, tuned_source_views.jl,
  tuned_current_kk.jl, tuned_audit_targets.jl, tuned_verify_postprocess.py,
  run_tuned_spectrum.jl, KKProjection.jl, ZhouGenerator.jl and their old helpers;
  REFERENCE_CODE/../receipts/selected_g.json (original exact accepted receipt).
TUNED_POSTPROCESS_PROFILE points to the original N12 profile. source_minimum_count
must remain 10: it governs the main calibration/leading post source view only.
The extension loads ALL saved L0/L1 vectors through source=false, including any
returned boundary-completion states. Production source_views already accepts
nev=24 or 40; there is no reason to edit it or relabel producer metadata.

Shell entry point:
  JULIA=/path/julia JULIA_PROJECT=/approved/FuzzifiED.jl PYTHON=/path/python3
  SPECTRUM_ROOT=$ROOT/checkpoints/k40 REFERENCE_CODE=$ROOT/reference/code
  RESULT_ROOT=$ROOT/results TUNED_POSTPROCESS_PROFILE=$ROOT/profile.toml
  bash $ROOT/code/postprocess.sh
Export these variables before invoking bash. Defaults N=12, JULIA_THREADS=96,
ACTION_THREADS=64, TUNED_BUILD_NATIVE=8, TUNED_BUILD_BLAS=64, RUN_CURRENT=1.
The package must be the original approved 673810... tree / 937658... composite.
Julia dependencies and NumPy are the existing offline v005 runtime; no installs.

Stages: old target audit, fresh main post/calibration/normalization, fresh current
prefix10 KK, independent main verifier, full L0/L1 KK+Gamma0, raw rank2 singlet
tower from new L2, independent extended verifier, plain window summary.
RUN_CURRENT=0 skips current diagnostics only; it does not create a full40 current
tower. No half-sector production or new current OPE is part of this script.

Every reusable edge must match the new source/target eigensystem payload hashes,
diagnostic hashes, generator and producer. cal/norm source_run_sha must equal
the new root. This intentionally fails if an old k24 post directory is supplied.
No energy-nearest eigenstate mapping or sign-only migration is performed.

Rank2 uses only the new root's L2 vectors. It exports raw higher spin2 singlets;
it does not claim new spin2 primary projection or arbitrary SO(5) CG factors.
Scalar raw amplitudes include the entire saved L0 window, including states whose
L1 lowering frontier is insufficient. Guarded Q contraction excludes uncertified
sources and exports the reason; no missing target is silently zero. Fixed k40
does not guarantee three excited scalar primaries or a complete upper window.

Low-N commands (fresh .95 N6 k40 eigenstates, not sign-flipped old vectors):
  julia --project=ENV --threads=4 REF/run_tuned_spectrum.jl prepare 6 .95 40 NEW OLD_BASE 4
  ZHOU_BLOCKS=s0_s0_L0,s0_s0_L1,s0_s0_L2,s0_s0_L3,s0_s1_L0,s0_s1_L1,s0_s1_L2 \
    julia --project=ENV --threads=4 REF/run_tuned_spectrum.jl solve 6 .95 40 NEW OLD_BASE 4
  Then postprocess.sh with N=6 TUNED_LOWN_SMOKE=1 JULIA_THREADS=4 ACTION_THREADS=2
  TUNED_BUILD_NATIVE=2 TUNED_BUILD_BLAS=2 and an approved N6 .95 profile.
The original reference files must retain their exact bytes. On the restricted
local Windows test only, hardlink creation failed; identical basis bytes were
copied first and then authenticated by the unchanged prepare stage. No metadata
was rewritten and no old eigenvectors were copied.
