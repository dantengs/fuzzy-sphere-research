"""Estimator worker runs only inside the two-field handoff directory."""
import json
from pathlib import Path
import sys

import numpy as np

from moments import extract


def run(stage):
    if stage not in ("ab", "c"):
        raise ValueError("unexpected prediction stage")
    for key in stage:
        with np.load(Path("inputs")/(key+".npz"), allow_pickle=False) as data:
            if set(data.files) != {"conn", "j"}:
                raise ValueError("handoff field mismatch")
            result = extract(data["conn"], data["j"])
        with (Path("pred")/(key+".json")).open("x") as f:
            json.dump(result, f, allow_nan=False, sort_keys=True, separators=(",", ":"))


if __name__ == "__main__":
    run(sys.argv[1])
