"""Read-only reduction of the three archived Stage 1 g=1 main checkpoints to stdout.
Run with python3 -B - < reduce_stage1.py, optionally passing a local points directory.
"""
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

ROOT = Path("/scratch/researcher/DQCP_PQMC_20261211_so5_v2/campaigns/stage1_ed_closure_20261211/points")
HASHES = {
    8: ["b2a98157a8635217ee0c56e55452d8688d07b9b3399b9e20f3b888e5dacb071a"],
    12: ["3e044ab34f9d0bcfdc0258709efcbdcdd1c9d34991722c547d6e4d1193072e9d",
         "dce28f53d9870f5e30c7231d301c14c1e279e8e20fd158199fd5e5d5fad05322"],
}
CHANNELS = ["phi_perp", "dJ", "tensor_T", "dT"]


def extract(root, n):
    tag = f"N{n}_g1.0"
    data = {k: [] for k in CHANNELS + ["weight", "chain_ids"]}
    data["sha256"] = HASHES[n]
    for i, expected in enumerate(HASHES[n]):
        path = root / tag / (tag + "_main_raw") / f"checkpoint_{i*256:04d}_{i*256+255:04d}.npz"
        sha = hashlib.sha256()
        with path.open("rb") as source:
            for chunk in iter(lambda: source.read(2**22), b""):
                sha.update(chunk)
        if sha.hexdigest() != expected:
            raise ValueError(f"Unexpected checkpoint SHA: {path}")
        with np.load(path, allow_pickle=False) as z:
            ids = z["chain_ids"].tolist()
            if ids != list(range(i*256, (i+1)*256)):
                raise ValueError("Unexpected chain ids")
            data["chain_ids"].extend(ids)
            for b in (1, 2, 3):
                if not np.all(z[f"B{b}_count"] == 120):
                    raise ValueError("Incomplete block")
            def total(key):
                return sum(z[f"B{b}_{key}"].real for b in (1, 2, 3))
            w = total("weight_numerator").reshape(len(ids))
            if not np.all(w > 0):
                raise ValueError("Nonpositive weight")
            data["weight"].extend(w.tolist())
            for key in CHANNELS:
                x = total("channel_" + key).reshape(len(ids), -1, 4).mean(axis=2)
                data[key].extend(x.tolist())
    return data


if __name__ == "__main__":
    root = Path(sys.argv[1]) if len(sys.argv) == 2 else ROOT
    print(json.dumps({n: extract(root, n) for n in HASHES}, allow_nan=False, separators=(",", ":")))
