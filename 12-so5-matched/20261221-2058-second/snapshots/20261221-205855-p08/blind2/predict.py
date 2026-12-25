"""The reporter has no input other than arrays of correlators."""
import sys,json
from pathlib import Path
import numpy as np
from extract import extract,extract_mc

def predict(folder):
    names=[]
    for inp in sorted(folder.glob("*.npz")):
        with np.load(inp,allow_pickle=False) as a:
            if set(a.files)=={"c","j"}:
                result=extract(a["c"],a["j"])
            elif set(a.files)=={"c","j","loo_c","loo_j"}:
                result=extract_mc(a["c"],a["j"],a["loo_c"],a["loo_j"])
            else: raise ValueError("unregistered fields")
        with inp.with_suffix(".json").open("x") as f:
            json.dump(result,f,indent=2,allow_nan=False,default=lambda x:x.tolist())
        names.append(inp.stem)
    if not names:raise ValueError("missing inputs")

if __name__=="__main__": predict(Path.cwd())
