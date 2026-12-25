"""One-way handoff. No energies, matrix elements, or reference directions leave the worker."""
from pathlib import Path
import numpy as np
import sys
source,folder=map(Path,sys.argv[1:3])
folder.mkdir()
for dest,path in [("a","continuum/curve200"),("b","continuum/curve300"),("c","step/curve200")]:
    with np.load(source/(path+".npz")) as a:
        if np.max(abs(np.imag(a["conn"])))>1e-9:raise RuntimeError("unexpected complex correlator")
        np.savez(folder/(dest+".npz"),c=a["conn"].real,j=a["j"].real)
