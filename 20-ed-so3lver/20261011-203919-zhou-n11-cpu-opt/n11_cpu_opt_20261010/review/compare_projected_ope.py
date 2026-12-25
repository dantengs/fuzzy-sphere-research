"""Fresh Q†GammaQ comparison with a separately hash-pinned immutable Gamma input.

Gamma itself is archived operator evidence; fresh Q contractions are recomputed.
Requires all Q source coordinates to exist in Gamma's authenticated gauge.
"""
import argparse
import csv
import hashlib
import json
import tomllib
from pathlib import Path
import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def matrix(path, shape):
    result = np.full(shape, complex(float("nan")))
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            i, j = int(row["row"])-1, int(row["column"])-1
            if not (0 <= i < shape[0] and 0 <= j < shape[1]) or np.isfinite(result[i, j]):
                raise ValueError("Invalid/duplicate Gamma coordinate")
            result[i, j] = complex(float(row["real"]), float(row["imag"]))
    if not np.isfinite(result).all():
        raise ValueError("Missing/nonfinite Gamma entries")
    return result


def near(a, b, atol=1e-7, rtol=1e-8):
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Invalid comparison arrays")
    error = float(np.max(abs(a-b), initial=0))
    if error > atol+rtol*max(float(np.max(abs(a), initial=0)), float(np.max(abs(b), initial=0))):
        raise ValueError(f"Projected OPE differs: {error}")
    return error


def assemble(channels, indices, kind):
    columns = sum(len(c["reference_energies"]) for c in channels)
    Q = np.zeros((len(indices), columns))
    lookup = {v: i for i, v in enumerate(indices)}
    if len(lookup) != len(indices):
        raise ValueError("Duplicate Gamma source indices")
    offset, labels = 0, []
    for c in channels:
        count = len(c["reference_energies"])
        local = np.asarray(c[kind], dtype=float).reshape(len(c["source_indices"]), count)
        for i, original in enumerate(c["source_indices"]):
            if original not in lookup:
                raise ValueError(f"Archived Gamma missing original source index {original}; full contraction not certified")
            Q[lookup[original], offset:offset+count] = local[i]
        labels.extend((c["C2"], e) for e in c["reference_energies"])
        offset += count
    return Q, labels


def run(comparison, gamma, identity, gamma_sha, identity_sha, normalization_reference=None):
    if sha(gamma) != gamma_sha or sha(identity) != identity_sha:
        raise ValueError("Gamma/identity pin differs")
    data = tomllib.loads(Path(comparison).read_text(encoding="utf-8"))
    meta = tomllib.loads(Path(identity).read_text(encoding="utf-8"))
    if data["status"] != "actual_production_array_subspace_projector_equivalence_pass":
        raise ValueError("Actual production comparison is required")
    if meta["source_L"] != 0 or meta["target_L"] not in (0, 2):
        raise ValueError("Expected Gamma L0 to L0/L2")
    source_sha = meta.get("source_sha", meta.get("source_eig_sha"))
    target_sha = meta.get("target_sha", meta.get("target_eig_sha"))
    si = meta.get("source_selected_indices", meta.get("source_original_indices"))
    ti = meta.get("target_selected_indices", meta.get("target_original_indices"))
    if meta.get("matrix_sha", gamma_sha) != gamma_sha:
        raise ValueError("Gamma matrix differs from identity")
    if meta["target_L"] == 0 and (si != ti or source_sha != target_sha):
        raise ValueError("Gamma0 source/target gauges differ")
    normalization_data = None
    if meta["target_L"] == 2:
        if normalization_reference is None:
            raise ValueError("Gamma2 needs validated Gamma0 normalization reference")
        normalization_data = json.loads(Path(normalization_reference).read_text())
        if (normalization_data["status"] != "fresh_Q_contraction_on_pinned_Gamma_pass" or
            normalization_data["comparison_sha256"] != sha(comparison) or normalization_data["target_L"] != 0):
            raise ValueError("Normalization reference belongs to a different comparison")
    G = matrix(gamma, (len(ti), len(si)))
    results = []
    for threshold in (.05, .1, .25, .5):
        channels = sorted((c for c in data["projection_channels"] if c["L"] == 0 and c["threshold"] == threshold), key=lambda c: c["C2"])
        targets = sorted((c for c in data["projection_channels"] if c["L"] == meta["target_L"] and c["threshold"] == threshold), key=lambda c: c["C2"])
        if not channels or not targets or any(c["source_sha"] != source_sha for c in channels) or any(c["source_sha"] != target_sha for c in targets):
            raise ValueError("Gamma gauge not bound to actual Q")
        old, labels = assemble(channels, si, "reference_Q")
        new, _ = assemble(channels, si, "optimized_Q")
        old_target, _ = assemble(targets, ti, "reference_Q")
        new_target, _ = assemble(targets, ti, "optimized_Q")
        for Q in (old, new, old_target, new_target):
            near(Q.T@Q, np.eye(Q.shape[1]))
        R, Rt = new.T@old, new_target.T@old_target
        A, B = old_target.conj().T@G@old, new_target.conj().T@G@new
        aligned = Rt.conj().T@B@R
        error = near(A, aligned)
        vacuum = min((i for i, (c, _) in enumerate(labels) if c == 0), key=lambda i: labels[i][1])
        phi = min((i for i, (c, _) in enumerate(labels) if c == 2), key=lambda i: labels[i][1])
        normalization = abs(A[phi, vacuum]) if normalization_data is None else next(r["normalization"] for r in normalization_data["results"] if r["threshold"] == threshold)
        if not np.isfinite(normalization) or normalization <= 1e-12:
            raise ValueError("Invalid phi/vacuum normalization")
        normalization_new = abs(aligned[phi, vacuum]) if normalization_data is None else normalization
        near(normalization, normalization_new)
        normalized_error = near(A/normalization, aligned/normalization_new)
        # A separate scalar contraction catches conjugation mistakes.
        probe = phi if normalization_data is None else 0
        if len(A):
            scalar = sum(old_target[i, probe].conjugate()*G[i,j]*old[j,vacuum] for i in range(len(ti)) for j in range(len(si)))
            near(scalar, A[probe,vacuum], atol=1e-11)
        results.append(dict(threshold=threshold, modes=len(labels), maximum_signed_amplitude_error=error,
                            normalization=float(normalization), maximum_normalized_amplitude_error=normalized_error))
    return dict(status="fresh_Q_contraction_on_pinned_Gamma_pass", results=results,
                Gamma_operator_evidence=meta.get("scope", "immutable archived coordinate matrix; no fresh Gamma operator build claimed"),
                source_L=meta["source_L"], target_L=meta["target_L"],
                normalization_reference_sha256=sha(normalization_reference) if normalization_reference else None,
                comparison_sha256=sha(comparison), gamma_sha256=gamma_sha, identity_sha256=identity_sha,
                reviewer_sha256=sha(__file__))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("comparison", "gamma", "identity", "gamma-sha", "identity-sha", "output"):
        p.add_argument("--"+name, required=True)
    p.add_argument("--normalization-reference")
    a = p.parse_args()
    result = run(a.comparison, a.gamma, a.identity, a.gamma_sha, a.identity_sha, a.normalization_reference)
    with Path(a.output).open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(json.dumps(result, indent=2))
