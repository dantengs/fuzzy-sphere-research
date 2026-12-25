# SO(5) Fuzzy-Sphere Projector AFQMC (`DQCP_PQMC`)

Sign-free projector Auxiliary-Field Quantum Monte Carlo (AFQMC) framework for the SO(5) fuzzy-sphere deconfined quantum criticality (DQCP) model, featuring QR-stabilized unequal-time Green's functions, zero-disconnected-noise spin-flip 9-channel spectroscopy, closed-form Hahn orthogonal pairing bases $(V_0, V_2, V_4)$ for the lowest SO(5) singlet gap $\Delta_S$, cross-platform resource telemetry, and 256-core `EPYC9755-384` Slurm deployment.

- **Full Physics & Telemetry Report**: [REPORT.md](REPORT.md)
- **Aggregated Cluster Analysis**: analysis_summary.json
- **Publication Figures**: fig1 (`fig1_small_n_ed_correlators.png`) · fig2 (`fig2_tcc_spectrum_comparison.png`) · fig3 (`fig3_large_n_crossing_and_drift.png`) · fig4 (`fig4_resource_telemetry_and_scaling.png`)

## Repository Layout

- `so5_sphere_qmc/` — Core Python package (17 implementation modules + 10 test modules, 33 unit tests):
  - `model.py`, `banded.py`, `contact_measure.py`: Overflow-free `gammaln` LLL vertices and vectorized banded contractions.
  - `afqmc.py`, `mala.py`: Sign-free projector AFQMC with pCN/MALA updates, QR stabilization, and Robbins-Monro warmup step auto-tuning.
  - `angular.py`: LLL spherical harmonic bands `Y_{L,M}` ($L\le 2$), spin-flip $\Gamma_3$ + $(2L+1)$-averaged multipoles ($S_L^{(\parallel)}, S_L^{(\perp)}, S_L^{(\text{iso})}$, $R_{\text{iso}}, R_\perp$, and ED-free `so5_anisotropy`).
  - `correlators.py`: Pseudo-unitary stabilized unequal-time Green's functions, zero-disconnected spin-flip 1-body & tensor channels, closed-form Hahn $(V_0, V_2, V_4)$ singlet GEVP, $A_\phi$ amplitude extraction, and self-calibrated $\Delta = 2 E / E_J$.
  - `ed.py`, `ed_correlators.py`: Exact finite-$\Theta$ ED benchmark reference for $N = 1\dots 5$.
  - `parallel.py`, `resources.py`: Single-threaded BLAS multi-process parallelism, atomic `.npz` batch checkpointing/resume, cross-platform RSS/CPU telemetry, and empirical scaling predictor.
  - `critical_analysis.py`: Two-point Richardson $\Delta\tau\to 0$ extrapolation, bootstrap crossing finder, and $1/N$ / $1/\sqrt{N}$ drift fits.
- `scripts/` — Local validation, scaling benchmark, Tcc extraction, and figure/report generation scripts.
- `cluster/` — `ResearchCluster` (`epyc9755-384`) Slurm batch scripts, remote pre-flight test runner, and 46-task production campaign orchestrator.
- `results/` — Local ED validation, scaling model, Tcc $N=5\text{--}12$ reference, 46 downloaded `EPYC9755-384` JSON runs, and 4 publication figures (`.png` + `.pdf`).

## Quick Start

### 1. Run Full Regression Test Suite (33 tests)
```powershell
$env:OPENBLAS_NUM_THREADS='1'; $env:OMP_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'
python -B -m unittest discover -s so5_sphere_qmc -t . -v
```

### 2. Run Multi-Process QMC with 9-Channel Spectroscopy & Telemetry
```powershell
$env:OPENBLAS_NUM_THREADS='1'
python -m so5_sphere_qmc --n 8 --g 0.890371 --theta 5.0 --slices 100 --warmup 200 --sweeps 1000 --chains 16 --workers 16 --method pcn --backend banded --multipoles --correlators --tau-max 0.5 --tau-step 1 --n-anchors 3 --measure-every 2
```

### 3. Cluster Deployment (`ResearchCluster` `epyc9755-384`, 256 physical cores)
- Remote workdir: `/scratch/researcher/DQCP_PQMC_20261130/`
- Pre-flight test: `bash /scratch/researcher/DQCP_PQMC_20261130/cluster/run_remote_tests.sh`
- Production submission: `sbatch /scratch/researcher/DQCP_PQMC_20261130/cluster/epyc9755_pqmc.sbatch`
