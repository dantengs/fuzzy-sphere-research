"""Check that the submitted run changes only size and the paper coupling."""

import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent
source = (ROOT / "FuzzifiED.jl/examples/so3lver/so5_dqcp_spectrum.jl").read_bytes()
run = (ROOT / "run_so5_n10_original.jl").read_bytes()
size_before = b"nm = 7"
coupling_before = "cpd_hmt = cpd_nn - 0.9 * cpd_ΔΔ".encode()
assert source.count(size_before) == 1
assert source.count(coupling_before) == 1
expected = source.replace(size_before, b"nm = 10", 1).replace(
    coupling_before, "cpd_hmt = cpd_nn - 0.9437 * cpd_ΔΔ".encode(), 1
)
assert run == expected
assert hashlib.sha256(run).hexdigest() == (
    "42dfa67fbae57f29bf9ed0506e03f63a34185da59bc5160c4a8b1ab82209a5aa"
)
print("EXACT_TWO_LINE_PHYSICS_CHANGE_OK")
