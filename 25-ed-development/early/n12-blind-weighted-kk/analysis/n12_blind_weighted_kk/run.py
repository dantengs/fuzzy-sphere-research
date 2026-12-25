"""Blind, local comparison of two lowering prescriptions on saved N12 KK edges."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
CUTS = (0.01, 0.03, 0.10)
GATE = 0.90
DELTA_MAX = 6.25
LADDER_MARGIN = 1.25
EPS = 1e-8
METHODS = ("hard", "weighted", "weighted_band")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def input_paths(source):
    kk = source / "kk" / "N12"
    parity = source / "physics" / "N12" / "parity.csv"
    return kk, [kk / "meta.json", parity, *sorted((kk / "edges").glob("*.f64"))]


def freeze(source, path):
    _, inputs = input_paths(source)
    if len(inputs) != 32:
        raise ValueError("Expected 30 saved KK edges, their metadata, and parity")
    if path.exists():
        raise FileExistsError(path)
    write_json(path, {
        "code": {name: sha(ROOT / name) for name in ("run.py", "protocol.md")},
        "source": str(source),
        "inputs": {p.relative_to(source).as_posix(): sha(p) for p in inputs},
        "numpy": np.__version__,
    })


def load(source, lock):
    manifest = json.loads(lock.read_text(encoding="utf-8"))
    if Path(manifest["source"]) != source or manifest["numpy"] != np.__version__:
        raise ValueError("Input root or NumPy version differs from the freeze")
    kk, paths = input_paths(source)
    if {p.relative_to(source).as_posix(): sha(p) for p in paths} != manifest["inputs"]:
        raise ValueError("Input hashes differ from the freeze")
    if {name: sha(ROOT / name) for name in manifest["code"]} != manifest["code"]:
        raise ValueError("Code or protocol differs from the freeze")
    meta = json.loads(paths[0].read_text(encoding="utf-8"))
    # Consume only raw blocks, raw edges and calibration. Projection metadata is unused.
    blocks, edges, cal = (meta[key] for key in ("blocks", "edges", "calibration"))
    alpha, e0, coeff = cal["alpha"], cal["E0"], np.array(cal["coefficients"])
    if alpha <= 0 or not np.all(np.isfinite([alpha, e0, *coeff])):
        raise ValueError("Invalid energy or generator calibration")
    parity = {}
    with paths[1].open(encoding="utf-8-sig", newline="") as file:
        for row in csv.DictReader(file):
            if row["window"] == "block":
                key = f"s{row['sA']}_s{row['sB']}_L{row['L']}"
                parity.setdefault(key, []).append(row)
    indexed = {}
    gauges = {}
    for edge in edges:
        key = f"s{edge['a']}_s{edge['b']}_L{edge['li']}"
        target = f"s{edge['a']}_s{edge['b']}_L{edge['lf']}"
        nt, ns = edge["nt"], edge["ns"]
        path = (kk / edge["bin"]).resolve()
        if path not in paths[2:] or sha(path) != edge["bin_sha256"]:
            raise ValueError(f"Bad or unapproved edge payload {path}")
        gauges.setdefault(key, edge["source_colsha"])
        if (gauges[key] != edge["source_colsha"] or len(gauges[key]) != ns
                or len(edge["target_colsha"]) != nt
                or edge["source_E"] != blocks[key]["energy"]
                or not np.allclose(edge["source_C2"], blocks[key]["c2"], rtol=0, atol=1e-5)):
            raise ValueError(f"Source gauge or eigenvalues disagree for {edge['key']}")
        raw = np.fromfile(path, dtype="<f8")
        if raw.size != 2 * nt * ns + 4 * ns or not np.all(np.isfinite(raw)):
            raise ValueError(f"Invalid raw edge {edge['key']}")
        operators = raw[:2 * nt * ns].reshape(2, ns, nt).transpose(0, 2, 1)
        matrix = np.einsum("i,its->ts", coeff, operators)
        gram = raw[2 * nt * ns:].reshape(2, 2, ns, order="F")
        norm = np.einsum("i,ijs,j->s", coeff, gram, coeff)
        saved = np.sum(matrix**2, axis=0)
        if np.any(saved > norm + EPS * np.maximum(1, np.abs(norm))):
            raise ValueError(f"Saved image exceeds full image on {edge['key']}")
        delta = alpha * (np.asarray(edge["target_E"]) - e0)
        if np.any(np.diff(delta) < -EPS):
            raise ValueError(f"Unsorted target spectrum on {edge['key']}")
        frontier = np.inf if edge["target_full"] else alpha * (edge["target_frontier"] - e0)
        indexed.setdefault(key, {})[edge["lf"]] = {
            "edge": edge, "target": target, "matrix": matrix, "norm": norm,
            "delta": delta, "frontier": frontier, "atol": alpha * edge["energy_atol"],
        }
    for outgoing in indexed.values():
        for item in outgoing.values():
            edge, target = item["edge"], item["target"]
            if edge["target_status"] in ("reused_run_window", "block_top_frontier"):
                if gauges[target] != edge["target_colsha"] or blocks[target]["energy"] != edge["target_E"]:
                    raise ValueError(f"Shared target gauge mismatch on {edge['key']}")
    return blocks, indexed, parity, alpha, e0


def subspaces(delta, matrix):
    values, vectors = np.linalg.eigh(matrix)
    if values.min() < -EPS:
        raise ValueError("Lowering Gram is not positive")
    kappa = np.maximum(values, 0) / (2 * (vectors**2).T @ delta)
    return {cut: vectors[:, kappa <= cut] for cut in CUTS}


def analyse(blocks, indexed, parity, alpha, e0):
    states, modes, sectors = [], [], []
    for key, block in sorted(blocks.items()):
        ell = int(key.rsplit("L", 1)[1])
        expected = {1} if ell == 0 else {ell - 1, ell, ell + 1}
        outgoing = indexed[key]
        if set(outgoing) != expected or ell > 3:
            raise ValueError(f"Unexpected outgoing edge set for {key}")
        delta = alpha * (np.asarray(block["energy"]) - e0)
        c2 = np.rint(block["c2"]).astype(int)
        x = np.asarray(block["x"])
        rows = sorted(parity[key], key=lambda row: int(row["index"]))
        if (len(rows) != len(delta)
                or not np.allclose([float(r["energy"]) for r in rows], block["energy"], rtol=0, atol=1e-9)
                or not np.allclose([float(r["C2"]) for r in rows], block["c2"], rtol=0, atol=1e-5)):
            raise ValueError(f"Parity rows are not bound to the block spectrum for {key}")
        p = np.array([int(r["P"]) for r in rows])
        frontier = min(item["frontier"] for item in outgoing.values())
        if any(0 < d <= DELTA_MAX and abs(c - raw) > 1e-5
               for d, c, raw in zip(delta, c2, block["c2"])):
            raise ValueError(f"Unresolved SO(5) Casimir for {key}")
        in_scope = (delta >= -EPS) & (delta <= DELTA_MAX)
        hard_scope = in_scope & (delta > EPS) & (delta < frontier - max(e["atol"] for e in outgoing.values()))
        eligible = hard_scope & (delta + LADDER_MARGIN < frontier) & (abs(p) == 1)
        result = {}
        for c in sorted(set(c2[eligible])):
            ids = np.flatnonzero(eligible & (c2 == c))
            grams = {method: np.zeros((len(ids), len(ids))) for method in METHODS}
            raise_gram = np.zeros_like(grams["weighted"])
            hard_raise = np.zeros(len(ids))
            image = np.zeros(len(ids))
            full_image = np.zeros(len(ids))
            band_omitted = np.zeros(len(ids))
            equal_image = np.zeros(len(ids))
            for lf, edge in sorted(outgoing.items()):
                same_c = abs(np.asarray(edge["edge"]["target_C2"]) - c) < 1e-5
                m = edge["matrix"][np.ix_(same_c, ids)]
                gap = edge["delta"][same_c, None] - delta[ids]
                weight = (2 * lf + 1) / (2 * ell + 1)
                nonzero_gap = abs(gap) > edge["atol"]
                cleaned = m * nonzero_gap
                lowered = 0.5 * (1 - gap) * cleaned
                band = gap <= LADDER_MARGIN
                for method, action in zip(METHODS, (m * (gap < -edge["atol"]), lowered, lowered * band)):
                    grams[method] += weight * (action.T @ action)
                raised = 0.5 * (1 + gap) * cleaned
                raise_gram += weight * (raised.T @ raised)
                hard_raise += weight * np.sum((m * (gap > edge["atol"]))**2, axis=0)
                image += weight * np.sum(m**2, axis=0)
                full_image += weight * edge["norm"][ids]
                band_omitted += weight * np.sum((lowered * ~band)**2, axis=0)
                equal_image += weight * np.sum((m * ~nonzero_gap)**2, axis=0)
            for xx, pp in sorted(set(zip(x[ids], p[ids]))):
                mask = (x[ids] == xx) & (p[ids] == pp)
                selected = ids[mask]
                d = delta[selected]
                sub = {method: matrix[np.ix_(mask, mask)] for method, matrix in grams.items()}
                leakage = max(float(np.max(np.abs(g[np.ix_(mask, ~mask)]), initial=0))
                              / max(1., float(np.max(np.abs(g)))) for g in grams.values())
                if leakage > 1e-7:
                    raise ValueError(f"Gram couples symmetry sectors in {key} C2={c}: {leakage}")
                qs = {method: subspaces(d, matrix) for method, matrix in sub.items()}
                fields = dict(block=key, L=ell, so5_c2=int(c), X=int(xx), P=int(pp))
                sector = dict(**fields, dimension=len(selected), leakage=leakage)
                for cut in CUTS:
                    for method in METHODS:
                        sector[f"{method}_rank_{cut:.2f}"] = qs[method][cut].shape[1]
                    for method in ("hard", "weighted_band"):
                        cosines = np.linalg.svd(qs[method][cut].T @ qs["weighted"][cut], compute_uv=False)
                        sector[f"weighted_vs_{method}_cosines_{cut:.2f}"] = json.dumps(cosines.tolist())
                sectors.append(sector)
                weights = {f"{m}_weight_{cut:.2f}": np.sum(qs[m][cut]**2, axis=1)
                           for m in METHODS for cut in CUTS}
                captured = np.ones_like(image)
                np.divide(image, full_image, out=captured, where=full_image > EPS)
                captured = np.clip(captured, 0., 1.)
                positions = np.flatnonzero(mask)
                for j, (idx, pos) in enumerate(zip(selected, positions)):
                    projection = {name: float(values[j]) for name, values in weights.items()}
                    robust = min(projection["weighted_weight_0.01"], projection["weighted_band_weight_0.01"]) >= GATE
                    low = max(projection["weighted_weight_0.10"], projection["weighted_band_weight_0.10"]) < GATE
                    hard, weighted, band = (projection[f"{m}_weight_0.03"] >= GATE for m in METHODS)
                    result[idx] = dict(
                        support="robust" if robust else "low" if low else "sensitive",
                        crosses_hard_vs_weighted=hard != weighted,
                        crosses_weighted_vs_band=weighted != band,
                        **projection,
                        weighted_k2=float(sub["weighted"][j, j]),
                        hard_k2=float(sub["hard"][j, j]),
                        lambda_image_capture=float(captured[pos]),
                        equal_energy_lambda_norm2=float(equal_image[pos]),
                        weighted_k2_above_band=float(band_omitted[pos]),
                        weighted_saved_comm_minus_delta=float((raise_gram[pos, pos] - sub["weighted"][j, j]) / 6 - d[j]),
                        hard_saved_comm_minus_delta=float((hard_raise[pos] - sub["hard"][j, j]) / 6 - d[j]),
                        hard_full_norm_comm_minus_delta=float(
                            (full_image[pos] - equal_image[pos] - 2 * sub["hard"][j, j]) / 6 - d[j]
                        ),
                    )
                q = qs["weighted"][CUTS[1]]
                energy, rotation = np.linalg.eigh((q.T * d) @ q)
                for rank, (mean, vector) in enumerate(zip(energy, (q @ rotation).T), 1):
                    dominant = int(np.argmax(vector**2))
                    mode_weights = {f"{m}_weight_{cut:.2f}": float(np.linalg.norm(qs[m][cut].T @ vector)**2)
                                    for m in METHODS for cut in CUTS}
                    missed = np.maximum(full_image[positions] - image[positions], 0)
                    missing_bound = (np.abs(vector) @ np.sqrt(missed))**2
                    modes.append(dict(**fields, mode=rank, delta=float(mean),
                                      sigma_delta=float(np.linalg.norm((d - mean) * vector)),
                                      dominant_index=int(rows[selected[dominant]]["index"]),
                                      dominant_weight=float(vector[dominant]**2),
                                      weighted_k2=float(vector @ sub["weighted"] @ vector),
                                      lambda_omitted_norm2_upper=float(missing_bound), **mode_weights,
                                      vector_json=json.dumps({rows[i]["index"]: float(v) for i, v in zip(selected, vector)})))
        for idx in np.flatnonzero(in_scope):
            metrics = result.get(idx, {})
            status = "eligible"
            if delta[idx] <= EPS:
                status = "vacuum"
            elif abs(p[idx]) != 1:
                status = "unresolved_parity"
            elif not eligible[idx]:
                status = "frontier_excluded"
            row = dict(block=key, L=ell, raw_index=int(rows[idx]["index"]), so5_c2=int(c2[idx]),
                       X=int(x[idx]), P=int(p[idx]), delta=float(delta[idx]), frontier=float(frontier),
                       status=status, original_lower_window_covered=bool(hard_scope[idx]))
            states.append((row, metrics))
    columns = list(next(metrics for _, metrics in states if metrics))
    return [dict(**row, **{name: metrics.get(name, "") for name in columns}) for row, metrics in states], modes, sectors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["freeze", "run"])
    parser.add_argument("source", type=Path, help="Existing N12 blind export inputs directory")
    parser.add_argument("--lock", type=Path, default=ROOT / "freeze.json")
    parser.add_argument("--output", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    source = args.source.resolve()
    if args.action == "freeze":
        freeze(source, args.lock)
        return
    states, modes, sectors = analyse(*load(source, args.lock))
    args.output.mkdir(exist_ok=False)
    for filename, rows in (("states.csv", states), ("modes.csv", modes), ("sectors.csv", sectors)):
        write_csv(args.output / filename, rows)
    write_json(args.output / "receipt.json", {
        "freeze_sha256": sha(args.lock),
        "outputs": {path.name: sha(path) for path in sorted(args.output.glob("*.csv"))},
        "states": len(states), "modes": len(modes), "sectors": len(sectors),
    })


if __name__ == "__main__":
    main()
