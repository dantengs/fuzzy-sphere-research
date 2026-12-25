"""One unshifted archived field per chain, field index 144, no chain generation."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from frontend import archive

T = 144
N_PAIRS = 12
K = np.arange(N_PAIRS)[:, None] + 8*np.arange(2)[None, :]
PAIRS = sorted({(100-v, 100+u) for offsets in K for u in offsets for v in offsets})
CUTS = sorted({t for row in PAIRS for t in row})
INDEX = np.array([[[PAIRS.index((100-v, 100+u)) for v in offsets] for u in offsets]
                  for offsets in K])
if len(PAIRS) != 44 or CUTS != list(range(81, 120)):
    raise ValueError("wrong pair geometry")


def difference(x, y):
    x, y = np.asarray(x), np.asarray(y)
    if x.shape != y.shape or not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ArithmeticError("invalid comparison")
    return float(np.max(abs(x-y)/np.maximum(1., np.maximum(abs(x), abs(y)))))


def unpack_driver(exe, run, blas, field):
    raw = subprocess.check_output([exe, run/"input.bin", blas], input=field)
    table = np.frombuffer(raw, dtype="<f8")
    if len(table) != 5+2*(3*len(CUTS)+17*len(PAIRS)) or not np.isfinite(table).all():
        raise ArithmeticError("unexpected fixed-field record")
    head = table[:5]
    v = table[5:].copy().view("<c16")
    m = len(CUTS)*3
    k = m+9*len(PAIRS)
    single = v[:m].reshape(len(CUTS), 3)
    two = v[m:k].reshape(len(PAIRS), 3, 3)
    spin = v[k:].reshape(len(PAIRS), 8)
    return dict(meta=head, one=single[100-K-CUTS[0]], late=single[100+K-CUTS[0]],
                raw=two[INDEX], single=single, pairs=two,
                j=spin[INDEX[:, 0, 0], 3])


def reconstruct(root, out, chain):
    run = root/"pq01/chains"/str(chain)
    info, table = archive.generation(run)
    source = json.loads((root/"mc01/meta.json").read_text())["resources"][chain]["source"]
    if (info["sha256"] != source["checkpoint_sha256"] or info["measurements"] != 288
            or info["input_sha256"] != archive.digest(run/"input.bin")):
        raise RuntimeError("archived chain changed")
    history = {k:table[k] for k in ("accepted", "collective_accept", "slice_steps",
                                     "collective_step", "rng_words", "field_sha256")}
    with tempfile.TemporaryDirectory(dir=out/"tmp") as work:
        file = Path(work)/"history.bin"
        archive.atomic(file, archive.pack(dict(history, indices=np.array([T], "<i4"))))
        data = subprocess.check_output([root/"audit_fields", run/"input.bin", file,
                                        "--stdout", "-"])
    digest = hashlib.sha256(data)
    if len(data) != 200*360*8 or digest.digest() != table["field_sha256"][T].tobytes():
        raise RuntimeError("field bytes changed")
    return run, table, data, dict(chain=chain, measurement=T, sha256=digest.hexdigest(),
                                  checkpoint=info["sha256"], input=info["input_sha256"])


def exterior_check(field, row):
    # Single audited field only. Build all spin Slater minors, including
    # every valley sector. The left bra uses matrix transpose on each
    # backward step because its coefficients are already conjugated.
    from validation import path
    from exact.basis import contact
    from fixed import states, slater
    layers = path.layers(5, 1., .04, np.frombuffer(field, "<f8").reshape(200, 360))
    _, ops = contact(5, states(5, 5), (0, 2, 4))
    maps = {i:path.exterior(layers[i], 5) for i in range(81, 119)}

    def arm(k, left):
        if left:
            end = 100+k
            v = slater(layers[end:][::-1].conj().transpose(0, 2, 1)).conj()
            steps = range(end-1, 99, -1)
        else:
            end = 100-k
            v = slater(layers[:end])
            steps = range(end, 100)
        batch = np.stack([v]+[op@v for op in ops]).reshape(4, 252, 252)
        for t in steps:
            a = maps[t].T if left else maps[t]
            batch = a @ batch @ a.T
        return batch.reshape(4, -1)

    left = [arm(k, True) for k in range(20)]
    right = [arm(k, False) for k in range(20)]
    both = np.stack([left[b-100] @ right[100-a].T for a, b in PAIRS])
    if np.any(both[:, 0, 0] == 0):
        raise ArithmeticError("singular exterior field")
    both /= both[:, :1, :1].copy()
    return dict(exterior_raw=difference(row["pairs"], both[:, 1:, 1:]),
                exterior_one=difference(row["single"][[a-81 for a,b in PAIRS]], both[:, 0, 1:]),
                exterior_late=difference(row["single"][[b-81 for a,b in PAIRS]], both[:, 1:, 0]))


def run(root, out, blas, chain):
    if chain not in range(64):
        raise ValueError("unregistered chain")
    folder, source, field, report = reconstruct(root, out, chain)
    row = unpack_driver(out/"fixed_driver", folder, blas, field)
    log_target, log_phys = row["meta"][:2]
    old = source["singlet_one"][T]
    weight = source["weight"][T]
    checks = dict(log_target=difference(log_target, source["target"][1025+2*T]),
                  weight=difference(np.exp(log_phys-log_target), weight),
                  one=difference(row["one"][:, 0], old[11::-1]),
                  late=difference(row["late"][:, 0], old[11:]),
                  raw=difference(row["raw"][:, 0, 0], source["singlet_two"][T]),
                  j=difference(row["j"], source["spin"][T, :, 3]))
    if chain == 0:
        checks.update(exterior_check(field, row))
    ok = max(checks.values()) < 2.e-8
    report.update(passed=ok, errors=checks)
    with (out/f"rows/{chain}.json").open("x") as f:
        json.dump(report, f, allow_nan=False)
    if not ok:
        raise ArithmeticError("fixed-field audit failed")
    with (out/f"rows/{chain}.npz").open("xb") as f:
        np.savez(f, **row, chain=chain, measurement=T, weight=weight,
                 pair_table=PAIRS, time_table=CUTS)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], int(sys.argv[4]))
