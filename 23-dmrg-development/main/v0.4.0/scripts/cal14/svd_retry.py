"""Optional recovery of a failed two-root expansion, confined to a fresh worker.

Use this script as the extension worker's solver in place of probe/solve14.py.
Keep the solver, the eight-module overlay and the input manifests immutable.
"""
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

import numpy as np
from scipy.linalg import svd


def checked_svd(a, *, full_matrices, overwrite_a):
    """Retry only the reduced real SVD used by truncate._directions."""
    if full_matrices or not overwrite_a or a.ndim != 2 or a.dtype != np.float64:
        raise ValueError("unexpected truncation SVD arguments")
    try:
        # A failed LAPACK call may have overwritten its work buffer. Always
        # keep the original matrix intact for the independent QR driver.
        return svd(a, full_matrices=False, overwrite_a=False, lapack_driver="gesdd")
    except np.linalg.LinAlgError:
        print("SVD_RETRY", a.shape, sha256(a.tobytes()).hexdigest(), flush=True)
        u, s, vt = svd(a, full_matrices=False, overwrite_a=False, lapack_driver="gesvd")
        norm = np.linalg.norm
        scale = max(norm(a), np.finfo(float).tiny)
        error = max(norm((u*s) @ vt-a)/scale, norm(u.T@u-np.eye(len(s))),
                    norm(vt@vt.T-np.eye(len(s))))
        bound = 128*np.finfo(float).eps*max(a.shape)
        if not (np.isfinite(error) and error <= bound and np.all(np.isfinite(s))
                and np.all(s >= 0) and np.all(s[1:] <= s[:-1])):
            raise np.linalg.LinAlgError(f"invalid gesvd result {error} (bound {bound})")
        print("SVD_RECOVERED", a.shape, float(error), float(bound), flush=True)
        return u, s, vt


def main():
    from spin_dmrg import truncate
    from policy import digest, need, read
    _, phase, role = sys.argv
    p = read(Path(phase)/"plan.json")
    solver = Path("probe/solve14.py")
    target = Path("speed/extension/overlay/truncate.py")
    need(role == "pair" and p["extension"] == digest("speed/extension/bundle.sha256") and
         p["svd_retry"] == digest(Path(__file__)) and p["solver"] == digest(solver)
         and Path(truncate.__file__).resolve() == target.resolve() and truncate.svd is svd,
         "unexpected SVD worker, solver or module")
    print("SVD_POLICY", json.dumps({k:p[k] for k in ("svd_retry","solver","extension")}), flush=True)
    truncate.svd = checked_svd
    sys.argv[0] = str(solver)
    runpy.run_path(str(solver),run_name="__main__")


if __name__ == "__main__":
    main()
