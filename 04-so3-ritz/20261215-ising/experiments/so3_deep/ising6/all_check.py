"""Independent replay on the compute node after both sets of receipts are locked."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check
from verify_all import verify_all


def main():
    # The archived checker reads this global when replaying the draws.
    check.SEEDS = (2067394126, 3797080694)
    status = check.main()
    if status:
        return status
    _, size, mc_path, ed_path, trial_path, output = sys.argv
    report = json.loads(Path(output).read_bytes())
    n = int(size)
    count = Counter((sum(k//2 for k in occ)-n*(n-1)//2, (-1)**sum(occ))
                    for occ in combinations(range(2*n), n))
    dims = [(l,x,count[l,x]-count[l+1,x]) for l in range(n*n//4+1) for x in (-1,1)]
    with np.load(mc_path) as mc, np.load(ed_path) as ed, np.load(trial_path) as trial, \
            np.errstate(invalid="raise", divide="raise", over="raise"):
        check.identical(ed, "dims_all", dims)
        verify_all(report,mc,ed,trial)
    with open("verified.json","x") as f:
        json.dump(report,f,allow_nan=False,sort_keys=True)
    return 0


if __name__=="__main__":
    sys.exit(main())
