"""verify_cartan.py — independent, read-only publication-to-CSV verification."""
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[3]
CASES = {
    "filtered": ("Filtered-results.zip", [[3, 4], [5, 6], [7]]),
    "extension": ("Extra-shell.zip", [[8]]),
}
HEADER = (
    "N verified_low_modes flags dE trial_count trial_w1 trial_w2 "
    "reference_count reference_weight same_cluster_weight "
    "max_trial_residual max_energy_discrepancy status"
).split()
LABELS = {"L2": 2, "C2": 3, "PH": -1}
ERRORS = {"H", *LABELS}
CLUSTER, TOL = 1e-8, 1e-7


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(rel):
    path = ROOT / rel
    assert path.resolve(strict=True) == path
    return path.read_bytes()


def unique(pairs):
    result = dict(pairs)
    assert len(result) == len(pairs)
    return result


def load(data):
    obj = json.loads(data, object_pairs_hook=unique)
    json.dumps(obj, allow_nan=False)
    return obj


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode("ascii")


def assessments(batch):
    filename, sizes = CASES[batch]
    ticket = batch + "1"
    rel = f"experiments/so3_deep/{batch}/{ticket}.json"
    receipt = read(rel)
    committed = subprocess.run(
        ["git", "--no-replace-objects", "-c", "protocol.allow=never",
         "cat-file", "blob", "HEAD:" + rel],
        cwd=ROOT, capture_output=True, check=True,
        env={**os.environ, "GIT_NO_LAZY_FETCH": "1",
             "GIT_OPTIONAL_LOCKS": "0"},
    ).stdout
    assert receipt == committed
    pin = load(receipt)
    assert pin["schema"] == "so3-publication-receipt/2"
    assert (pin["ticket"], pin["archive"]) == (ticket, filename)
    archive = read(f"scratch/so3_{batch}/{ticket}/{filename}")
    assert sha(archive) == pin["sha256"]

    rows = []
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        manifest = z.read("sources.json")
        assert sha(manifest) == pin["sources"]
        meta = load(manifest)
        assert meta["schema"] == "so3-publication/2"
        names = z.namelist()
        assert len(names) == len(set(names)) == pin["count"]
        assert names == sorted([*meta["files"], "sources.json"])
        groups = meta["groups"]
        assert [g["sizes"] for g in groups] == sizes
        raw_names = [f'raw/{g["raw"]}.json' for g in groups]
        assert sorted(raw_names) == sorted(
            p for p in names if p.startswith("raw/"))
        for g, name in zip(groups, raw_names):
            assert name.count("/") == 1 and ".." not in name
            data = z.read(name)
            assert sha(data) == meta["files"][name]
            doc = load(data)
            group = doc["assessments"]
            assert doc["verified"] is True
            assert [a["n"] for a in group] == doc["sizes"] == g["sizes"]
            assert sha(canonical(group)) == doc["calibration"] == g["calibration"]
            rows.extend(group)
    assert [a["n"] for a in rows] == [n for part in sizes for n in part]
    return rows


def weights(probe, count):
    if probe is None:
        return None
    w = probe["weights"]
    assert probe["norm"] >= 0
    assert (w is not None) == (probe["norm"] > 1e-12)
    if w is not None:
        assert len(w) == count and all(x >= 0 for x in w)
        assert math.fsum(w) <= 1.00000011
    return w


def reference_pair(a):
    ref = a["reference"]
    modes = ref["modes"]
    prior = a["pre_rotation"]
    n = len(modes)
    assert 0 < n == len(prior) <= a["basis"]
    assert prior == sorted(prior)
    bounds = [0] + [i for i in range(1, n)
                    if prior[i] - prior[i - 1] > CLUSTER] + [n]
    accepted = []
    first = []
    for cid, (lo, hi) in enumerate(zip(bounds, bounds[1:])):
        cut = hi == n and n < a["basis"]
        block = []
        for i in range(lo, hi):
            mode = modes[i]
            assert mode["cluster"] == cid and mode["cut"] is cut
            err, labels = mode["errors"], mode["labels"]
            assert set(err) == ERRORS and set(labels) == set(LABELS)
            assert min(err.values()) >= 0
            if (not cut and all(x < TOL for x in err.values())
                    and all(abs(labels[k] - v) < TOL
                            for k, v in LABELS.items())):
                block.append(i)
        accepted.extend(block)
        if block and not first:
            first = block
    assert accepted == ref["indices"]["J"]
    p = weights(ref["probes"].get("J"), n)
    total = math.fsum(p[i] for i in first) if first and p is not None else None
    return [modes[i]["E"] for i in first], total


def reconstruct(a):
    flags = a["flags"]
    assert isinstance(flags, list)
    assert a["verified_low_modes"] is (not flags)
    end = a["trial_paths"]["J"][-1]
    roots = end["roots"]
    assert end["depth"] == 64
    assert roots == sorted(roots) and 1 <= len(roots) <= 2
    assert len(roots) == min(2, end["label_rank"])
    for key in ERRORS:
        assert len(end[key]) == len(roots) and min(end[key]) >= 0

    gap = roots[1] - roots[0] if len(roots) == 2 else None
    count = 1 + int(gap is not None and gap <= CLUSTER)
    w = weights(a["connected"]["J"], len(roots))
    individual = ([None, None] if w is None else (w + [None])[:2])
    combined = None if w is None else math.fsum(w[:count])
    residual = max(max(end[k][:count]) for k in ERRORS)
    energies, total = reference_pair(a)
    discrepancy = None
    if energies:
        discrepancy = max(abs(roots[0] - max(energies)),
                          abs(roots[count - 1] - min(energies)))

    status = "MISSING"
    if len(energies) == 2 and combined is not None and total is not None:
        if residual >= CLUSTER or discrepancy >= TOL:
            status = "UNRESOLVED"
        elif abs(combined - total) > 1e-5 * max(1., abs(total)):
            status = "MISMATCH"
        else:
            status = ("ONE_AGREES", "TWO_AGREE")[count - 1]

    return [a["n"], a["verified_low_modes"], "|".join(flags), gap,
            count, *individual, len(energies), total, combined,
            residual, discrepancy, status]


def main():
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site
            and sys.flags.dont_write_bytecode):
        raise RuntimeError
    assert ROOT == Path(
        r"C:\Users\researcher\.codex\worktrees\dqcp-so3-mc\dqcp_standalone")
    assert Path.cwd().resolve() == ROOT
    batch, = sys.argv[1:]
    assert batch in CASES
    rows = assessments(batch)
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(HEADER)
    for a in rows:
        row = reconstruct(a)
        assert len(row) == len(HEADER)
        writer.writerow(row)
    expected = stream.getvalue().encode("utf-8-sig")
    actual = read(f"scratch/so3_deep/cartan1/{batch}.csv")
    assert actual == expected
    print("PASS", sha(actual), len(rows))


if __name__ == "__main__":
    try:
        main()
    except BaseException as exc:
        tb = exc.__traceback__
        while tb.tb_next:
            tb = tb.tb_next
        print(type(exc).__name__, tb.tb_lineno)
        sys.exit(1)
