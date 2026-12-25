# analysis/ — primary/descendant analyses of the Tcc outputs

Full description (rules, provenance, regression, limits): docs/en/ANALYSIS.md（原路径 `../docs/en/ANALYSIS.md`） ·
中文：docs/zh/ANALYSIS.md（原路径 `../docs/zh/ANALYSIS.md`）.

Three rules decide which eigenstates are primaries. Each lives in one directory, with its code, frozen
rules, tests and the downstream steps that use it:

| Directory | Rule | Scope |
|---|---|---|
| `hardgate/` | **A** — hard K/P split of the KK generator (ω < 0 → K), κ = K²/(2Δ̄) valley threshold pre-registered from N6–10, raw-weight gate 0.90, descendant span (option B), tracking across N, OPE | N5–12, the formal run (blindpd v0.5.1); `tools/kappa_threshold.py` (the shared κ_c); `channels/phiphiJ/` (N12 φφJ) |
| `n12_blind_weighted_kk/` | **B** — linear weight (1 − ω)/2 of arXiv:2611.03817 eq. (4.2) | N12; reviewed, superseded by C (see its `REVIEW.md`) |
| `n12_blind_switch_kk_v3/` | **C** — bounded switch f_w = clip((w − ω)/2w, 0, 1), w ∈ {0, 0.25, 0.5}; `family/` (incoherent) and `family/coherent/` family closure | N12 |

`tools/localize.py` fills the data-root placeholders of a rule-A template config from a paths file
(`paths.example.json` shows the keys). Data are not in the repository.

For new rule-A runs on the manuscript-validation branch, use [hardgate_v055](hardgate_v055/README.md)
from that directory with the existing localized config and a new output directory:

```powershell
python -X utf8 -B -m blindpd.formal <localized-config.json> <new-output>
```

The v0.5.2 and v0.5.4 directories preserve the earlier frozen checks. The original
`hardgate/` directory remains the source for reproducing the v0.5.1 run.

Machine paths: the frozen records (freezes, manifest-listed configs and docs, receipts) contained the absolute
paths of the machine where they were frozen. In this repository those roots are replaced by tokens `${NAME}`
(`tools/redact.py`); `REDACTIONS.json` gives, for each such file, the SHA-256 of the original and of the
redacted bytes. Code that checks a freeze (for example `family.py` checks the SHA of the v3 `freeze.json`)
therefore runs on a copy restored with `redact.py restore` and the private root file of that machine; on
another machine, freeze anew with your own inputs.

Boundary: no code under `hardgate/blindpd`, `n12_blind_*` reads published P/D labels or values.
`hardgate/comparison/unblind.py` contains the published Table III values and may only be run on a frozen
result (it checks the MANIFEST first). Do not open it while developing or reviewing an analysis.

Python: 3.10 with NumPy 2.2.6 and pandas 2.3.3 for A (blindpd), B and C (versions recorded in the freezes);
`channels/phiphiJ/analyse.py` needs Python ≥ 3.11 (`tomllib`) and Julia 1.11 for `export_checkpoints.jl`.
Set `OPENBLAS_NUM_THREADS=1` and run with `python -X utf8 -B`.

```powershell
# rule A, formal run (cwd analysis/hardgate). The localized config must be on the same drive as the inputs:
# blindpd records input paths relative to the grandparent directory of the config file.
python -X utf8 -B ..\tools\localize.py config\blind_audit_v1.template.json <paths.local.json> <work>\blind\config\blind_audit_v1.json
python -X utf8 -B -m blindpd.formal <work>\blind\config\blind_audit_v1.json <work>\blind\results\gate090
python -X utf8 -B tools\kappa_threshold.py <N12 inputs>\kappa_pool <out>\threshold_from_raw.json

# rule B (cwd analysis/n12_blind_weighted_kk), then rule C (needs B's results for summarize.py)
python -X utf8 -B run.py run <N12 inputs> --lock freeze_v2.json
cd ..\n12_blind_switch_kk_v3
python -X utf8 -B test_v3.py
python -X utf8 -B run.py run <N12 inputs> <threshold_from_raw.json>
python -X utf8 -B summarize.py; python -X utf8 -B spectrum.py; python -X utf8 -B modes_readout.py; python -X utf8 -B charge_fit.py
cd family;   python -X utf8 -B test_family.py;   python -X utf8 -B family.py run <N12 inputs> <threshold>;   python -X utf8 -B readout.py <N12 inputs> <threshold>
cd coherent; python -X utf8 -B test_coherent.py; python -X utf8 -B coherent.py run <N12 inputs> <threshold>; python -X utf8 -B readout.py

# N12 phi-phi-J (cwd analysis/hardgate/channels/phiphiJ)
python -X utf8 -B analyse.py --input <bundle> --old-raw <N12 inputs> --cg-table <cg_factors.json> --julia <julia.exe> --out <new dir>
```

Every step of B and C checks its freeze (code, protocol, tests, input hashes) before running, and the
downstream steps check the upstream `results/receipt.json`; outputs go to `results/` (not committed).
`results_receipts/` keeps the receipts and summaries of the frozen runs of 2026-11-05 for comparison.
