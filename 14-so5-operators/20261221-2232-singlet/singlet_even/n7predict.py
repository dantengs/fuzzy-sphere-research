"""Use the registered all-even estimator with no alternate operator set."""
import json
from pathlib import Path

import numpy as np

from .analysis import exact


if __name__=="__main__":
    for tag in "ab":
        with np.load(Path("inputs")/(tag+".npz"),allow_pickle=False) as z:
            if set(z.files) != {"conn","j"}:
                raise ValueError("handoff fields")
            result = exact(7,z["conn"],z["j"])
        with (Path("pred")/(tag+".json")).open("x") as f:
            json.dump(result,f,allow_nan=False,sort_keys=True,separators=(",",":"))
