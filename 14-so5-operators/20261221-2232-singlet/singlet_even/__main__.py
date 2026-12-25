"""From dqcp_standalone, run python -m singlet_even pack 5 combined.npz handoff.npz,
then python -m singlet_even predict 5 handoff.npz mc.json --sha256 <printed digest>.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .analysis import prepare, predict


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=["pack","predict"])
    parser.add_argument("n", type=int)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--sha256")
    parser.add_argument("--plan", type=Path)
    a = parser.parse_args()
    if a.operation == "predict" and (not a.sha256 or a.plan):
        parser.error("predict requires an authenticated two-field handoff only")
    if a.sha256 and sha256(a.source.read_bytes()).hexdigest() != a.sha256:
        raise ValueError("source digest mismatch")
    if a.operation == "pack":
        relatives = None
        if a.plan:
            plan = json.loads(a.plan.read_text())
            mc = plan["mc"]
            if (mc["n"] != a.n or plan["chains"] != 64 or mc["dt"] != 0.04
                    or mc["slices"] != 200 or mc["pairs"] != [[100-i,100+i] for i in range(12)]):
                raise ValueError("unexpected projection or stream layout")
            relatives = mc["relatives"]
        with np.load(a.source, allow_pickle=False) as fields:
            handoff = prepare(a.n, fields, relatives=relatives)
        with a.out.open("xb") as f:
            np.savez(f, **handoff)
    else:
        with np.load(a.source, allow_pickle=False) as fields:
            result = predict(a.n, dict(fields))
        with a.out.open("x") as f:
            json.dump(result, f, allow_nan=False, sort_keys=True, separators=(",", ":"))
    a.out.chmod(0o400)
    print(sha256(a.out.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
