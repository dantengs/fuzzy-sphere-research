"""Input loading. Pure numpy/pandas; no network, no writes to inputs."""
import hashlib, json, os
import numpy as np
import pandas as pd


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


READ_LOG = {}          # v0.3.2: every binary input actually read -> sha256 (verified against the exporter's bin_sha256)


def read_f64(path, expected_sha=None):
    """Read a little-endian float64 payload; verify its content hash when the exporter recorded one (A5)."""
    h = sha256_file(path)
    if expected_sha is not None and h != expected_sha:
        raise ValueError(f"input binary content hash mismatch: {path}")
    READ_LOG[os.path.abspath(path)] = h
    return np.fromfile(path, dtype="<f8")


def tree_hashes(paths):
    """sha256 of every regular file below each path (file or directory), keyed by absolute path."""
    out = {}
    for p in paths:
        if os.path.isfile(p):
            out[os.path.abspath(p)] = sha256_file(p)
        elif os.path.isdir(p):
            for d, _, fs in os.walk(p):
                for f in sorted(fs):
                    q = os.path.join(d, f); out[os.path.abspath(q)] = sha256_file(q)
        else:
            raise FileNotFoundError(p)
    return out


def load_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


class SizeData:
    """All exported KK data of one N (one Tcc run directory)."""

    def __init__(self, export_dir, physics_dir, N):
        self.N = N
        self.export_dir = export_dir
        self.meta = load_json(os.path.join(export_dir, "meta.json"))
        cal = self.meta["calibration"]
        self.coeff = np.array(cal["coefficients"], float)
        self.alpha = float(cal["alpha"])
        self.E0 = float(cal["E0"])
        self.blocks = self.meta["blocks"]
        self.edges = {(e["a"], e["b"], e["li"], e["lf"]): e for e in self.meta["edges"]}
        self._cache = {}
        # physical (PH) parity of raw block states
        par = pd.read_csv(os.path.join(physics_dir, "parity.csv"))
        par = par[par.window == "block"]
        self.parity = {}
        for (a, b, L), g in par.groupby(["sA", "sB", "L"]):
            key = f"s{a}_s{b}_L{L}"
            if key not in self.blocks:
                continue
            E = np.array(self.blocks[key]["energy"])
            g = g.sort_values("index")
            if len(g) != len(E) or np.max(np.abs(g.energy.values - E)) > 1e-9:
                raise ValueError(f"parity.csv does not match block {key} at N={N}")
            self.parity[key] = g.P.values.astype(int)
        self.input_hashes = {"meta.json": sha256_file(os.path.join(export_dir, "meta.json")),
                             "parity.csv": sha256_file(os.path.join(physics_dir, "parity.csv"))}

    def delta(self, E):
        return self.alpha * (np.asarray(E) - self.E0)

    def edge_arrays(self, a, b, li, lf):
        """Calibrated reduced generator matrix M[t,s] and full image norms per source."""
        k = (a, b, li, lf)
        if k in self._cache:
            return self._cache[k]
        e = self.edges[k]
        nt, ns = e["nt"], e["ns"]
        path = os.path.join(self.export_dir, e["bin"])
        raw = read_f64(path, e.get("bin_sha256"))
        if raw.size != 2 * nt * ns + 4 * ns:
            raise ValueError(f"bad edge payload size {path}")
        O1 = raw[:nt * ns].reshape((nt, ns), order="F")
        O2 = raw[nt * ns:2 * nt * ns].reshape((nt, ns), order="F")
        G = raw[2 * nt * ns:].reshape((2, 2, ns), order="F")
        M = self.coeff[0] * O1 + self.coeff[1] * O2
        full = np.einsum("i,ijs,j->s", self.coeff, G, self.coeff)
        out = dict(M=M, full=full, sE=np.array(e["source_E"]), tE=np.array(e["target_E"]),
                   sC2=np.array(e["source_C2"]), tC2=np.array(e["target_C2"]),
                   frontier=(np.inf if e["target_frontier"] is None else float(e["target_frontier"])), atol=float(e["energy_atol"]),
                   status=e["target_status"], li=li, lf=lf)
        self._cache[k] = out
        return out
