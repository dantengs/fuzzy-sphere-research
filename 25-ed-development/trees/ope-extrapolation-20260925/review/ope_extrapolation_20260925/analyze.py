"""Audit matched SO(5) DQCP paper OPE points and compare finite-size fits.

Run from any directory with Python 3 and NumPy. This is a read-only analysis of
existing ED results; outputs are written beside this script.
"""
from __future__ import annotations

import csv
import hashlib
import os
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE_ROOT = Path(os.environ["OPE_DATA_ROOT"]) if "OPE_DATA_ROOT" in os.environ else (
    ROOT if (ROOT / "ope_route/results/n11_gstar/n11_four_paper_channels.csv").is_file()
    else ROOT.parents[1]
)
SO5 = Path(os.environ["OPE_SO5_ROOT"]) if "OPE_SO5_ROOT" in os.environ else SOURCE_ROOT.parent / "SO5 DQCP fuzzy sphere"
BASE = SO5 / "optimization/n10_publication_bundle_inputs_20260909/v4/ope"
N11 = SOURCE_ROOT / "ope_route/results/n11_gstar/n11_four_paper_channels.csv"
N10_FRESH = SOURCE_ROOT / "ope_route/results/n10_final/n10_paper_channels.csv"
CHANNELS = {
    "phi_phi_S": ("f_phi_phi_s_projected", "phi_phi_SO5_singlet_S"),
    "phi_phi_J": ("f_phi_phi_j_projected", "phi_phi_SO5_current_J"),
    "phi_phi_T14": ("f_phi_phi_t_projected", "phi_phi_SO5_14_tensor_T"),
    "phi_phi_stress": ("f_phi_phi_stress_projected", "phi_phi_spacetime_stress"),
}


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def fit(ns: list[int], ys: list[float], degree: int, power: float = 1.0) -> tuple[np.ndarray, np.ndarray, float]:
    x = np.asarray(ns, dtype=float) ** (-power)
    X = np.column_stack([x**p for p in range(degree + 1)])
    coeff, _, rank, _ = np.linalg.lstsq(X, np.asarray(ys), rcond=None)
    assert rank == degree + 1
    residual = np.asarray(ys) - X @ coeff
    return coeff, residual, float(np.linalg.cond(X))


def main() -> None:
    snapshot = read(BASE / "input_snapshot.csv")
    n11_rows = read(N11)
    n10_rows = read(N10_FRESH)
    assert [int(r["nm"]) for r in snapshot] == [6, 7, 8, 9, 10]
    assert {r["channel"] for r in n11_rows} == {v[1] for v in CHANNELS.values()}
    assert all(r["normalization"] == "paper_unit_2pt" for r in snapshot)
    assert all("validated" in r["source_status"] for r in snapshot)
    assert all(r["status"] == "finite_size_paper_normalized_OPE_estimate" for r in n11_rows)

    checks = []
    for filename, path in [
        ("N6_10_snapshot", BASE / "input_snapshot.csv"),
        ("N11_four_channels", N11),
        ("N10_independent", N10_FRESH),
    ]:
        checks.append(dict(role=filename, path=str(path), sha256=sha(path), check="local_payload_hashed"))
    for n, path in [
        (9, SO5 / "SO5DQCP_branches/shared_artifacts/remote_results/clusterseu_prod_20260905_kk_n9_projected_ope/projected_ope.csv"),
        (10, SOURCE_ROOT / "zw_v0.0.3/evidence/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3/projected_ope.csv"),
    ]:
        want = snapshot[n - 6]["source_sha256"]
        got = sha(path)
        assert got == want, (n, got, want)
        checks.append(dict(role=f"N{n}_projected_origin", path=str(path), sha256=got, check="matches_frozen_manifest"))
    for n in (6, 7, 8):
        p = SO5 / f"SO5DQCP_branches/so5-dqcp-n11-census-scale_a25da0f/git_snapshot/dqcp_reproduction/dqcp_k_projection/results/nm{n}_projected_ope/projected_ope.csv"
        raw = read(p)[0]
        for old, _ in CHANNELS.values():
            assert abs(float(raw[old]) - float(snapshot[n - 6][old])) < 1e-12
        assert raw["normalization"] == "paper_unit_2pt"
        checks.append(dict(role=f"N{n}_archival_numeric_crosscheck", path=str(p), sha256=sha(p), check="four_values_and_normalization_match_snapshot; archival_copy_not_source_hash"))
    n5_path = SO5 / "SO5DQCP_branches/so5-dqcp-n11-census-scale_a25da0f/git_snapshot/dqcp_reproduction/dqcp_k_projection/results/nm5_projected_ope/projected_ope.csv"
    n5 = read(n5_path)[0]
    assert n5["normalization"] == "paper_unit_2pt" and n5["status"] == "dqcp_projected_ope_validated"
    assert int(n5["nm"]) == 5 and float(n5["v0"]) == -0.86429
    checks.append(dict(role="N5_archival_sensitivity_point", path=str(n5_path), sha256=sha(n5_path), check="paper_normalized_projected_validated; low_N_only"))
    write(HERE / "source_checks.csv", checks)

    pts = []
    for name, (old, new) in CHANNELS.items():
        pts.append(dict(channel=name, N=5, g=-float(n5["v0"]), value=float(n5[old]),
                        source_sha256=sha(n5_path), origin="validated_low_N_archival_sensitivity_only"))
        for r in snapshot:
            pts.append(dict(channel=name, N=int(r["nm"]), g=-float(r["v0"]), value=float(r[old]),
                            source_sha256=r["source_sha256"], origin="validated_September_projected_paper_unit_2pt"))
        r = next(r for r in n11_rows if r["channel"] == new)
        assert int(r["N"]) == 11 and abs(float(r["g"]) - 0.9753477137817606) < 1e-14
        pts.append(dict(channel=name, N=11, g=float(r["g"]), value=float(r["finite_size_ope_estimate"]),
                        source_sha256=sha(N11), origin="independent_Zhou_density_paper_normalized"))
        old10 = next(r for r in snapshot if int(r["nm"]) == 10)
        if name == "phi_phi_J":
            half = read(SOURCE_ROOT / "ope_route/results/n10_half_weight11/paper_phi_phi_J.csv")[0]
            fresh_value = float(half["f_phi_phi_J"])
        else:
            fresh = next(r for r in n10_rows if r["channel"] == new)
            fresh_value = float(fresh["finite_size_ope_estimate"])
        assert abs(fresh_value - float(old10[old])) < 1e-12
    for r in snapshot:
        pts.append(dict(channel="phi_phi_S_over_T14", N=int(r["nm"]), g=-float(r["v0"]),
                        value=float(r["f_s_over_f_t_projected"]), source_sha256=r["source_sha256"],
                        origin="ratio_of_validated_September_paper_normalized_channels"))
    pts.append(dict(channel="phi_phi_S_over_T14", N=5, g=-float(n5["v0"]),
                    value=float(n5["f_phi_phi_s_projected"]) / float(n5["f_phi_phi_t_projected"]),
                    source_sha256=sha(n5_path), origin="ratio_of_validated_low_N_archival_sensitivity_only"))
    n11_s = next(r for r in n11_rows if r["channel"] == CHANNELS["phi_phi_S"][1])
    n11_t = next(r for r in n11_rows if r["channel"] == CHANNELS["phi_phi_T14"][1])
    pts.append(dict(channel="phi_phi_S_over_T14", N=11, g=float(n11_s["g"]),
                    value=float(n11_s["finite_size_ope_estimate"]) / float(n11_t["finite_size_ope_estimate"]),
                    source_sha256=sha(N11), origin="ratio_of_independent_Zhou_paper_normalized_channels"))
    write(HERE / "input_points.csv", pts)

    rows, loos, predictions = [], [], []
    for name in list(CHANNELS) + ["phi_phi_S_over_T14"]:
        pp = {r["N"]: r["value"] for r in pts if r["channel"] == name}
        for max_n in (10, 11):
            for min_n, degree, power in ((6, 1, 1.0), (7, 1, 1.0), (6, 2, 1.0),
                                         (5, 1, 1.0), (5, 2, 1.0),
                                         (6, 1, 0.5), (7, 1, 0.5), (5, 1, 0.5)):
                ns = list(range(min_n, max_n + 1))
                ys = [pp[n] for n in ns]
                c, resid, cond = fit(ns, ys, degree, power)
                model = "a+b/sqrt(N)" if power == 0.5 else f"a+b/N{'+c/N2' if degree == 2 else ''}"
                rows.append(dict(channel=name, endpoint_N=max_n, model=model,
                                 sizes=";".join(map(str, ns)), n_points=len(ns), dof=len(ns)-degree-1,
                                 a_infinity=c[0], b_coefficient=c[1], c_coefficient=c[2] if degree == 2 else "",
                                 rss=float(resid @ resid), rmse=float(np.sqrt(np.mean(resid**2))),
                                 max_abs_residual=float(np.max(np.abs(resid))), condition_number=cond))
            ns = list(range(6, max_n + 1))
            for power in (1.0, 0.5):
                model = "a+b/N" if power == 1.0 else "a+b/sqrt(N)"
                for missing in ns:
                    train = [n for n in ns if n != missing]
                    c, _, _ = fit(train, [pp[n] for n in train], 1, power)
                    pred = c[0] + c[1] * missing ** (-power)
                    loos.append(dict(channel=name, endpoint_N=max_n, model=model, omitted_N=missing,
                                     a_infinity=c[0], held_out_prediction=pred,
                                     held_out_residual=pp[missing]-pred))
                if max_n == 11:
                    for min_n in (5, 6):
                        train = list(range(min_n, 11))
                        c, _, _ = fit(train, [pp[n] for n in train], 1, power)
                        pred = c[0] + c[1] * 11 ** (-power)
                        predictions.append(dict(channel=name, model=model, training_sizes=";".join(map(str, train)),
                                                n11_observed=pp[11], n11_predicted=pred,
                                                n11_residual=pp[11]-pred, n11_absolute_residual=abs(pp[11]-pred)))
    write(HERE / "fit_results.csv", rows)
    write(HERE / "loo_results.csv", loos)
    write(HERE / "n11_predictions.csv", predictions)


if __name__ == "__main__":
    main()
