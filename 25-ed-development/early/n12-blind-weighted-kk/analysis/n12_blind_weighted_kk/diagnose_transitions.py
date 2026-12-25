"""Post-freeze ablations for the three N12 candidates that lost strong support."""

import argparse
import json
from pathlib import Path

import numpy as np

import run


TARGETS = (("s0_s1_L3", 2), ("s0_s1_L3", 4), ("s0_s2_L2", 6))
STRESS = ("s0_s0_L2", 2)
WIDTHS = (0.15, 0.25, 0.35)
BINS = ("near_minus_one", "deep_lowering", "shallow_lowering", "near_plus_one", "other_raising")
CUT = run.CUTS[1]


def stress_scale(blocks, parity, e0):
    key, index = STRESS
    row = next(r for r in parity[key] if int(r["index"]) == index)
    energy = blocks[key]["energy"][index - 1]
    if int(row["P"]) != 1 or abs(float(row["C2"])) > run.EPS or abs(float(row["energy"]) - energy) > 1e-9:
        raise ValueError("Stress anchor does not match the frozen raw basis")
    return 3 / (energy - e0)


def diagnose(key, index, edges, states, width):
    subject = states[key, index]
    labels = ("so5_c2", "X", "P")
    sector = sorted(
        (s for (block, _), s in states.items() if block == key and s["status"] == "eligible"
         and all(s[k] == subject[k] for k in labels)),
        key=lambda s: s["raw_index"],
    )
    indices = np.array([s["raw_index"] - 1 for s in sector])
    column = indices.tolist().index(index - 1)
    delta = np.array([s["delta"] for s in sector])
    ell, c2 = subject["L"], subject["so5_c2"]
    variants = ("hard", "weighted", "weighted_near_minus_only", "weighted_off_only",
                "weighted_lowering_only", "hard_with_weighted_raising",
                "weight_only_near_resonance", "weight_only_off_resonance",
                *(f"weight_only_{name}" for name in BINS), *(f"revert_{name}" for name in BINS))
    grams = {name: np.zeros((len(sector), len(sector))) for name in variants}
    entries = []
    rising_rows = []
    for lf, edge in sorted(edges[key].items()):
        target_ids = np.flatnonzero(abs(np.asarray(edge["edge"]["target_C2"]) - c2) < 1e-5)
        gap = edge["delta"][target_ids, None] - delta
        image = edge["matrix"][np.ix_(target_ids, indices)] * np.sqrt((2 * lf + 1) / (2 * ell + 1))
        active = abs(gap) > edge["atol"]
        down = gap < -edge["atol"]
        near_minus = active & (abs(gap + 1) <= width)
        near_plus = active & (abs(gap - 1) <= width)
        regions = dict(zip(BINS, (
            near_minus, down & (gap < -1 - width), down & (gap > -1 + width),
            near_plus, active & (gap > 0) & ~near_plus,
        )))
        if not np.array_equal(sum(regions.values()), active.astype(int)):
            raise ValueError("Energy-gap bins must partition nondegenerate transitions")
        resonant = near_minus | near_plus
        hard = image * down
        weighted = image * (1 - gap) / 2 * active
        actions = {
            "hard": hard, "weighted": weighted,
            "weighted_near_minus_only": weighted * near_minus,
            "weighted_off_only": weighted * (active & ~resonant),
            "weighted_lowering_only": weighted * down,
            "hard_with_weighted_raising": np.where(down, hard, weighted),
            "weight_only_near_resonance": np.where(resonant, weighted, hard),
            "weight_only_off_resonance": np.where(resonant, hard, weighted),
        }
        for name, mask in regions.items():
            actions[f"weight_only_{name}"] = np.where(mask, weighted, hard)
            actions[f"revert_{name}"] = np.where(mask, hard, weighted)
            for row in np.flatnonzero(mask[:, column]):
                entries.append({
                    "bin": name, "target_L": lf, "target_row": int(target_ids[row] + 1),
                    "target_delta": float(edge["delta"][target_ids[row]]),
                    "omega": float(gap[row, column]),
                    "lambda_norm2": float(image[row, column]**2),
                    "hard_norm2": float(hard[row, column]**2),
                    "weighted_norm2": float(weighted[row, column]**2),
                })
                if gap[row, column] > edge["atol"]:
                    rising_rows.append((weighted[row, column]**2, hard[row], weighted[row]))
        for name, action in actions.items():
            grams[name] += action.T @ action
    # Single-column edits isolate the largest rising entries of the subject itself.
    rising_rows.sort(key=lambda row: -row[0])
    for count in (1, 2):
        add = grams["hard"].copy()
        drop = grams["weighted"].copy()
        for _, hard_row, weighted_row in rising_rows[:count]:
            hard_with_rising = hard_row.copy()
            hard_with_rising[column] = weighted_row[column]
            weighted_without_rising = weighted_row.copy()
            weighted_without_rising[column] = 0
            add += np.outer(hard_with_rising, hard_with_rising) - np.outer(hard_row, hard_row)
            drop += np.outer(weighted_without_rising, weighted_without_rising) - np.outer(weighted_row, weighted_row)
        grams[f"hard_add_top_{count}_rising"] = add
        grams[f"weighted_drop_top_{count}_rising"] = drop
    projections = {}
    for name, gram in grams.items():
        q = run.subspaces(delta, gram)[CUT]
        projections[name] = {
            "weight": float(np.sum(q[column]**2)), "rank": int(q.shape[1]),
            "K2": float(gram[column, column]),
        }
    totals = {
        name: {field: sum(r[field] for r in entries if r["bin"] == name)
               for field in ("lambda_norm2", "hard_norm2", "weighted_norm2")}
        for name in BINS
    }
    for name in ("hard", "weighted"):
        np.testing.assert_allclose(projections[name]["weight"], subject[f"{name}_weight_{CUT:.2f}"], atol=1e-12)
        np.testing.assert_allclose(projections[name]["K2"], subject[f"{name}_k2"], atol=1e-12)
        np.testing.assert_allclose(projections[name]["K2"], sum(t[f"{name}_norm2"] for t in totals.values()), atol=1e-12)
    return {
        "block": key, "raw_index": index, "delta": subject["delta"], "so5_c2": c2,
        "P": subject["P"], "lambda_image_capture": subject["lambda_image_capture"],
        "resonance_half_width": width, "sector_source_indices": (indices + 1).tolist(),
        "bin_totals": totals, "projections": projections,
        **({"transitions": sorted(entries, key=lambda r: -r["weighted_norm2"])} if width == 0.25 else {}),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    lock = run.ROOT / "freeze_v2.json"
    blocks, edges, parity, alpha, e0 = run.load(args.source.resolve(), lock)
    new_alpha = stress_scale(blocks, parity, e0)
    ratio = new_alpha / alpha
    for outgoing in edges.values():
        for edge in outgoing.values():
            for field in ("delta", "atol", "frontier"):
                edge[field] *= ratio
    rows, _, _ = run.analyse(blocks, edges, parity, new_alpha, e0)
    states = {(s["block"], s["raw_index"]): s for s in rows}
    assert abs(states[STRESS]["delta"] - 3) < 1e-14
    results = [diagnose(*target, edges, states, width) for target in TARGETS for width in WIDTHS]
    payload = {
        "input_freeze_sha256": run.sha(lock), "stress_anchor": STRESS,
        "stress_delta": states[STRESS]["delta"], "delta_scale_ratio": ratio,
        "projection_kappa_cut": CUT, "projection_weight_gate": run.GATE, "results": results,
    }
    args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
