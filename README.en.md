# Fuzzy sphere research

[中文首页](README.md) · [Source and document index](index/) · [References](index/literature.md) · [Contributing](CONTRIBUTING.md)

This archive follows a question across several methods. Given a finite sphere, which low-energy state did a calculation isolate, and how does that identification affect a gap or a scaling dimension? It includes reproducibility studies, original numerical experiments, failed approaches and analytical notes. Most research notes are in Chinese.

| Model | Suggested entry points |
|---|---|
| Two-flavor 3D Ising | [Exact diagonalization (ED)](19-ed-ising/), [symmetry-resolved ED](20-ed-so3lver/), [variational spectra](04-so3-ritz/), [stochastic series](07-ising-series/), [block Lanczos](11-ising-block-lanczos/), [conformal perturbation theory](26-spectroscopy/analysis/ising_cpt_public/) |
| Four-flavor Ising | [Projector quantum Monte Carlo (PQMC) and small-system ED](03-ising-sphere/20261211-ising/fuzzy_ising_3d_v2/) |
| Single-cone chiral Ising, Gross–Neveu–Yukawa (GNY) | [Model, sampler and ED](03-ising-sphere/20261210-gny/ising_sphere_v2/) and [validation notes](24-mc-development/gny/VALIDATION_ARXIV_2611_37075.md) |
| SO(5) deconfined quantum critical point (DQCP) | [ED](21-ed-tcc/20261112-152324-public/), [density matrix renormalization group (DMRG)](23-dmrg-development/), [PQMC](01-so5-pqmc/), [variance and estimator studies](13-so5-estimators/), [finite-size spectroscopy](26-spectroscopy/), [published Monte Carlo data reanalysis](27-mc-reanalysis/) |

The local DMRG development line targets SO(5) DQCP. The Ising perturbation study uses published spectra, including matrix product state results. The [O(5) vector model](22-ed-o5-vector/) is a separate system.

## Reproduce a small check

Use an isolated Python environment. Run these commands from the repository root. The checks use local files, without cluster access. The recorded environment is in [VALIDATION.md](VALIDATION.md).

```sh
python -B tools/archive.py verify
python -m pip install numpy scipy sympy mpmath PyPDF2
python -B tools/check_models.py --full
python -B tools/replay_tables.py
python -B 23-dmrg-development/restore.py
```

The full option selects 35 tests from three specific Python modules. The replay starts from included tables, regenerates ten derived tables in a temporary directory and checks synthetic cases for a published Monte Carlo dataset. It does not regenerate wavefunctions or raw chains. Use `python -B tools/archive.py list` to see historical deployment names. Restore files into a new directory with `python -B tools/archive.py restore ../sources all`. For DMRG, see the [snapshot list](23-dmrg-development/snapshots.tsv) and keep v0.3.0 and v0.4.0 together.

Older branches include known failures, decoded reference spectra and superseded conventions. Keep them separate from new blinded studies. Review all historical scripts before running them, particularly paths, job submission commands and output destinations. See [ARCHIVE.md](ARCHIVE.md) for missing inputs and provenance.

Please [open an issue](https://github.com/dantengs/fuzzy-sphere-research/issues/new) or [send a pull request](https://github.com/dantengs/fuzzy-sphere-research/compare) in English or Chinese. Reproduction failures, counterexamples, suggestions and attribution corrections are welcome. Cite the original papers and software for the method you use, along with the repository revision and path. Original contributions are distributed under the [MIT license](LICENSE). Third-party materials retain their own licenses. See [credits](ACKNOWLEDGMENTS.md) and [BibTeX](references.bib).
