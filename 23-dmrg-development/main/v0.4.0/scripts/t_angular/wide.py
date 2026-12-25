"""Open follow-up on the already saved N6 / N8 state. Never import an external MPS."""
from pathlib import Path
import sys
import tempfile

from trial import CASES,run


def wide(n,variant):
    prior = Path("../pilot")/("trial-"+{6:"44532",8:"44534"}[n])
    _,low,M = CASES[n]
    options = dict(direct=(8.,0.,0.,M,16,1e-14),relax=(2.,0.,0.,M,16,1e-14),
                   pulse=(8.,0.,1e-7,M,16,1e-14),space=(8.,0.,0.,M,32,1e-14),
                   medium=(2.,0.,0.,2*low,16,1e-14),loose=(8.,0.,0.,M,16,1e-8),
                   mild=(2.,0.,0.,M,16,1e-8))
    with tempfile.TemporaryDirectory(prefix="wide-") as work:
        run(n,variant,work,origin=prior,options=options[variant])


if __name__=="__main__":
    wide(int(sys.argv[1]),sys.argv[2])
