"""Cold T starts, switching back to the original penalty after four single sweeps."""
import sys
import tempfile

from trial import run


if __name__=="__main__":
    lam = dict(cold8=8.,cold2=2.,cold1=1.,coldhalf=.5)
    tag = sys.argv[2]
    with tempfile.TemporaryDirectory(prefix="cold-") as work:
        run(int(sys.argv[1]),tag,work,cold=lam[tag])
