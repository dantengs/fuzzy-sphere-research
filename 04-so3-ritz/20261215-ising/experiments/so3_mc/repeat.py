"""Post-freeze, independent repetition of the fixed d=4 VMC uncertainty experiment."""
import json
from pathlib import Path
import sys

import numpy as np

from analyse import vmc
from sample import PLAN, sha, vmc_group
from states import Local, sampler, CHANNELS

REPEATS = 128
SEED = 2026121373


def repeat(n, dest):
    cfg = dict(PLAN["vmc"], seed=SEED)
    model = Local(n, PLAN["g"])
    size, unrank = sampler(n)
    raw = []
    for r in range(REPEATS):
        raw.append([vmc_group(model, size, unrank, cfg, r*cfg["groups"]+j)
                    for j in range(cfg["groups"])])
    data = np.stack(raw)
    assert np.isfinite(data).all()
    if not np.array_equal(data[0, 0], vmc_group(model, size, unrank, cfg, 0)):
        raise ArithmeticError("bad repeat")
    file = dest/f"repeat_n{n}.npz"
    np.savez_compressed(file, data=data)
    main = [vmc(row, n, CHANNELS)[-1] for row in data]
    for row in main:
        if sorted(row["estimates"]) != sorted(["E0", "J", "phi", "S", "T"]):
            raise ArithmeticError(row["diagnostics"])
    print(n, len(main), "completed", flush=True)
    return dict(file=file.name, sha256=sha(file), results=[x["estimates"] for x in main])


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    folder.mkdir(parents=True, exist_ok=False)
    info = dict(seed=SEED, repeats=REPEATS, plan=PLAN, script=sha(Path(__file__)))
    for count in PLAN["n"]:
        info[str(count)] = repeat(count, folder)
    (folder/"repeat.json").write_bytes((json.dumps(info, allow_nan=False)+"\n").encode())
