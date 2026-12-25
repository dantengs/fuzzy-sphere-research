"""Pre-freeze probe: map diagnostics with checks disabled (data properties only, no family results)."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(HERE))
import coherent as co
old = Path(sys.argv[1])
blocks, indexed, parity, _, _, alpha, e0 = co.run.load(old / "inputs", old / "threshold_from_raw.json", co.V3 / "freeze.json")
info = co.block_info(blocks, parity, alpha, e0)
phi, diag = co.generator_maps(indexed, info, check=False)
print(json.dumps({k: v for k, v in diag.items()}, indent=1))
print("maps", len(phi), sorted(f"{c}<-{b}" for c, b in phi))
