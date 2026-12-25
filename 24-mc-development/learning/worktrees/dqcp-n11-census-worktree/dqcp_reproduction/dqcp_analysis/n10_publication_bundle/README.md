# N=10 publication bundle

`n10_bundle.py` packages already frozen ResearchCluster analysis products.  It does
not run ED, submit jobs, or overwrite an output directory.  It requires Python
3.9+ and the standard library only.

Build on the login node (after the upstream products have been staged):

```bash
python3 n10_bundle.py build --output /scratch/researcher/.../n10_publication_bundle \
  --builder-git-revision FULL_40_HEX_COMMIT \
  --v4 /scratch/researcher/.../v4 --kk /scratch/researcher/.../kk/merged \
  --ope10 /scratch/researcher/.../ope10 --threshold /scratch/researcher/.../threshold/merged \
  --census /scratch/researcher/.../n10_workers8
python3 n10_bundle.py validate --output /scratch/researcher/.../n10_publication_bundle
python3 n10_bundle.py verify-package --output /scratch/researcher/.../n10_publication_bundle
```

The builder has an embedded release contract that pins the full SHA-256 digest
of every upstream artifact; any mismatch is fatal. `artifact_manifest.json`
pins every scientific CSV. `receipt.json` deliberately contains operational
fields and is not part of that manifest or package digest.

Scientific scope: N=10 finite-size material is complete; continuum tables are
conditional diagnostics with nonstatistical envelopes. Tprime is projected and
has nonzero variance, not an exact Hamiltonian eigenstate. Threshold warnings
0012, 0022, and 0030 are policy-sensitive, never upgraded, and not eigensolver
failures. A complete 2pt/CG/phase mapping is unavailable.
