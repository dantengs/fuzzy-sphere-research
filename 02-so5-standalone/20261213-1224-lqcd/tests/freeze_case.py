"""Select a reproducible rotation and overlap rounding counterexample."""
import argparse
import json
from pathlib import Path

import numpy as np

from frontend import archive


def select(replay,output):
    summary=json.loads((replay/"replay.json").read_text())
    source=replay/"replay.bin"
    if (not summary["passed"] or summary["sha256"]!=archive.digest(source)
            or not summary["final_fields_bitwise"] or summary["exact_rng_sweeps"]!=1520):
        raise ValueError("unverified trajectory reconstruction")
    values=archive.read(source)
    # This sweep distinguishes both matrix products independently.
    indices=np.flatnonzero(values["sweeps"]==483)
    if indices.size!=1:
        raise ValueError("expected sweep 483, zero-based")
    for k in ("fields","sweeps","target","weight","log_components"):
        values[k]=values[k][indices]
    fixture=output/"bridge.bin"
    if fixture.exists() or (output/"bridge.json").exists():
        raise FileExistsError("choose an empty destination")
    archive.atomic(fixture,archive.pack(values))
    archive.write_json(output/"bridge.json",dict(kind="reconstructed-collective-fields/1",
             selected_sweep=483,sha256=archive.digest(fixture),reconstruction=summary))
    print(fixture,archive.digest(fixture))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay",type=Path)
    parser.add_argument("output",type=Path)
    select(**vars(parser.parse_args()))
