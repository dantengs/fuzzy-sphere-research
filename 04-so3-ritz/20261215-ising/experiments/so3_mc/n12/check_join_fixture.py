"""Independent synthetic join oracle. No project imports."""
import hashlib, io, json, os, platform, zipfile
from itertools import combinations_with_replacement
from pathlib import Path
import numba
import numpy as np
import scipy

def need(ok):
    if not ok:
        raise ArithmeticError("JOIN_FIXTURE_EVIDENCE_MISMATCH")

def read(p, limit=2**20):
    need(p.is_file() and not p.is_symlink() and 0 < p.stat().st_size <= limit)
    return p.read_bytes()

def sha(data):
    return hashlib.sha256(data).hexdigest()

def wire(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode() + b"\n"

def oracle():
    names = "vac2 J2 phi2 S2 T1 vac1 J1 phi1".split()
    origins = [{"vac", "vac2"}, {"vac", "vac2", "J", "J2"},
               {"vac", "vac2", "phi", "phi2"}, {"vac", "vac2", "S2"},
               {"T", "T1"}, set(), set(), set()]
    flags = {k + "/NO_EMPIRICAL_DELETE_SPREAD" for k in names[:5]}
    for ch in ("T", "phi", "J", "vac"):
        for a, b in combinations_with_replacement("01" if ch == "T" else "12", 2):
            key = f"{ch}/{a}{b}/"
            flags.add(key + "IDENTICAL_SIGNED_DELETIONS")
            for code in ("NO_SAMPLED_MASS", "SAMPLED_MASS_LOST_ON_DELETION", "SAMPLED_CONCENTRATION"):
                flags.update(key + level + "/" + code for level in ("all", "2", "1"))
    paths = sorted(flags)
    r = np.array([[f.partition("/")[0] in group for group in origins] for f in paths], dtype=np.uint8)
    need(r.shape == (125, 8) and r.sum() == 218)
    need(r.sum(axis=0).tolist() == [31, 62, 62, 32, 31, 0, 0, 0])
    # Axes are case, target, then original/final/flag triplets and five evidence fields.
    v = np.zeros((252, 8, 14), dtype=np.uint8)
    v[-1, [1, 2, 4], :3] = [[2, 0, 2], [1, 0, 1], [0, 0, 1]]
    v[1:126, :, 6] = r
    v[126:251, :, 7] = r
    v[-1, :5, 6:8] = 1
    v[:, :, 8] = v[:, :, 6] | v[:, :, 7]
    v[:, :, 3:6] = np.maximum(v[:, :, :3], v[:, :, 6:9])
    v[:, :, 9] = 1
    v[:, :5, 10] = 1
    v[:, :, 11] = 1
    v[-1, 1, 9:12] = [0, 0, 2]
    v[-1, 4, 11] = 0
    v[:, :, 12] = 1 - v[:, :, 8]
    v[:, :, 13] = (v[:, :, 5] == 0) & (v[:, :, 10] == 1)
    signed = np.array([[-3, .5, 1, -8, 7, 0, -1, -1],
                       [4, .5, 0, -8, 7, 0, -1, -1],
                       [4, .5, 0, 4, 0, 1, 2, .125],
                       [4, .5, 0, 4, 0, 1, 2, .125]], dtype="<f8")
    return names, paths, dict(routing=r, states=v, signed=signed, rejected=np.ones(8, dtype=np.uint8))

def run(label, source, out):
    source, out = Path(source), Path(out)
    need(label == "jfixture" and all(p.is_dir() and not p.is_symlink() for p in (source, out)))
    need(not any(out.iterdir()) and not any(a.resolve().is_relative_to(b.resolve())
         for a, b in ((source, out), (out, source))))
    record = dict(schema="so3-join-recheck/1", label=label, status="FAILED",
                  synthetic_only=True, physical_data=False, verified=False)
    try:
        versions = [platform.python_version(), np.__version__, scipy.__version__, numba.__version__]
        need(versions == ["3.9.25", "2.0.2", "1.13.1", "0.60.0"] and numba.get_num_threads() == 1)
        need(all(os.getenv(k) == "1" for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS")))
        need(all(os.getenv(k) in (None, "1") for k in ("SLURM_CPUS_PER_TASK", "BLIS_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")))
        here = Path(__file__).resolve().parent
        files = [here / f for f in ("direct.py", "direct.json", "direct_verify.py",
                 "direct_join.py", "join_fixture.py")] + [here.parent / "states.py"]
        sources = {p.name: sha(read(p)) for p in files}
        need({p.name for p in source.iterdir()} == {"audit.json", "raw.npz"})
        names, paths, arrays = oracle()
        audit = read(source / "audit.json")
        digest = json.loads(audit)["raw_sha256"]
        need(audit == wire(dict(schema="so3-join-fixture/1", label=label, status="COMPLETE",
             synthetic_only=True, physical_data=False, production_replay=False, labels=names,
             paths=paths, versions=versions, sources=sources, raw_sha256=digest)))
        data = read(source / "raw.npz", 65536)
        need(sha(data) == digest)
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            need(sorted(z.namelist()) == sorted(k + ".npy" for k in arrays))
            for key, expected in arrays.items():
                entry = z.getinfo(key + ".npy")
                buf = io.BytesIO()
                np.save(buf, expected, allow_pickle=False)
                need(entry.compress_type == zipfile.ZIP_STORED and entry.file_size == buf.tell())
                need(z.read(entry) == buf.getvalue())
        need(all(sha(read(p)) == sources[p.name] for p in files))
        need(read(source / "audit.json") == audit and read(source / "raw.npz") == data)
        record.update(status="PASS", verified=True, paths=125, associations=218, cases=252,
                      rejections=8, sources=sources, checker_sha256=sha(read(Path(__file__))),
                      fixture_audit_sha256=sha(audit), fixture_raw_sha256=digest, versions=versions)
    finally:
        with (out / "audit.json").open("xb") as stream:
            stream.write(wire(record))
