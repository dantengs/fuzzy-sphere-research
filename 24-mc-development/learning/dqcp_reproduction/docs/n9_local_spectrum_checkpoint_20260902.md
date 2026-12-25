# N=9 SO(5) DQCP local-spectrum checkpoint

Date: 2026-09-02  
Status at the independent validation snapshot: sectors 1--4 completed; sector 5 onward continues sequentially under the single guarded runner. This remains a partial checkpoint, not a complete spectrum.

## Model and run definition

- Model: four fermion flavours, half filling, `Sp(2) ~= Spin(5)` DQCP.
- `N_orb=9`, `U0=1`, package `V0=-0.9150` (physical `V/U=0.9150`).
- Zero-Cartan spectrum split into the same 20 exact discrete-symmetry sectors as the N=10 workflow.
- 50 Ritz states per sector, `eig_tol=1e-8`, `ncv=110`, 16 FuzzifiED threads.
- Locked runtime: Julia 1.10.12, FuzzifiED 1.3.0, FuzzifiED_jll 1.2.4+0.
- Host memory: 61.613 GiB total; 39.88 GiB free at the first launch.
- Guard: minimum 24 GiB free before each sector, 28 GiB process cap, 180-minute timeout per sector.

The existing N=9 OPE calculation is not rerun locally: its charged/weight-(1,1) basis has dimension 24,221,144 and was designed for a 384-GiB remote node. The zero-weight full spectrum is much smaller and is the local target here.

## Completed-sector quality gate

| quantity | result |
|---|---:|
| configuration count | 29,549,824 |
| sector labels | `[1,1,1,1,1]` |
| basis dimension | 942,277 |
| retained states | 50 |
| Hamiltonian nonzeros | 124,123,887 |
| ARPACK iterations | 636 |
| wall time | 735.552 s |
| peak working set | 5.419 GiB |
| maximum Hamiltonian residual | `4.194e-10` |

Sectors 1--4 each contain exactly 50 rows and have matching completed/exit-code-0 JSON records. Sector 1 therefore passes the originally recorded memory, convergence, and residual gates; the independent validator below applies the same schema, label, key, and residual checks to every available sector.

## Resume-safe execution

Runner:

`dqcp_analysis/run_local_n9_spectrum.ps1`

Run root:

`dqcp_analysis/local_runs/20260902T114400_n9_spectrum_local`

The runner skips an already complete 50-row sector, launches every remaining sector as a fresh Julia process, records per-sector JSON/stdout/stderr, and merges only after exactly 20 sector CSV files exist. A failed or interrupted sector does not invalidate earlier sectors.

The active background launcher PID at dispatch was `34944`; process identity is not treated as durable provenance. The durable state is the set of per-sector CSV/JSON files in the run root.

## Acceptance condition for final N=9 spectrum

1. Exactly 20 sector artifacts, each with 50 states.
2. Every sector terminates normally within the memory/time guards.
3. Maximum Hamiltonian residual remains below `5e-7`.
4. Merged spectrum contains identifiable vacuum, SO(5) current, and stress states.
5. Current calibration gives `Delta_J=2`; stress must remain close to 3.
6. Representation labels are canonical, with no unresolved `C2=` placeholder in the low-energy comparison window.

Until those conditions pass, the available sector energies are a compute checkpoint rather than a claimed complete N=9 spectrum.

## Independent validation and normalization gate

Validator:

`dqcp_analysis/validate_normalize_n9_spectrum.py`

Run it without starting Julia:

```powershell
& C:/Users/researcher\AppData\Local\Programs\Python\Python314\python.exe -B dqcp_analysis\validate_normalize_n9_spectrum.py dqcp_analysis\local_runs\20260902T114400_n9_spectrum_local
```

During a partial run it writes `n9_spectrum_manifest.json` and `n9_spectrum_validation.json`, reports completed/missing sectors, exits with code 2, and withholds the normalized CSV. After all gates pass it exits with code 0 and additionally writes `so5_nm9_spectrum_normalized.csv` using the established N=8-compatible columns `nm,u0,v0,calibration,...`, augmented by `max_h_residual`.

The full gate independently requires: exact 20-by-50 CSV/JSON inventory; exact `(sector_index,state_index)` key uniqueness; the worker's exact sector-index-to-discrete-label map; finite canonical `ell`/SO(5) labels in the paper comparison window `Delta < 5.5`; `max(h_residual) < 5e-7`; an even singlet vacuum; current calibration `Delta_J=2`; and `|Delta_stress-3| < 0.05`. If the legacy merge artifacts are present, they are compared row-by-row with the independent normalization.

Current validator snapshot (2026-09-02 16:06 China Standard Time): completed sectors `[1,2,3,4]`, 200 raw states, maximum Hamiltonian residual `1.2461615427914213e-7`, and missing sectors `[5,...,20]`. All four available sectors pass the strict `<5e-7` residual gate. The manifest/validation reports are therefore authoritative partial artifacts, and no N=9 normalized spectrum is yet authorized.
