"""Run three sweeps from a frozen v4 input. Each binary gets a new directory.

python3 smoke.py INPUT.bin OPENBLAS FRESH_DIR ORIGINAL SHADOW COMBINED
"""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys


def smoke(source, blas, root, *binaries):
    root.mkdir()
    digest = sha256(source.read_bytes()).hexdigest()
    env = dict(LC_ALL="C", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    ref = None
    for i, binary in enumerate(binaries):
        output = root/str(i)
        output.mkdir()
        cmd = [binary,source,output,blas,f"smoke-{i}",digest,"--stop-after","3"]
        with (output/"stdout.json").open("xb") as out, (output/"stderr").open("xb") as err:
            subprocess.run(cmd,env=env,stdout=out,stderr=err,check=True)
        result = json.loads((output/"stdout.json").read_bytes())
        if result["sweeps"]!=3 or result["resumed"]!=0:
            raise RuntimeError(f"bad cursor for {binary}")
        if i==1:
            profile = result["sampling_profile"]
            if (profile["r_screen_mode"]!=2 or profile["r_shadow_mismatches"]!=0
                    or b"OVERLAP_AUDIT " not in (output/"stderr").read_bytes()):
                raise RuntimeError("second binary must be the shadow build")
        path = output/"checkpoints"
        state = path/(path/"latest").read_text().strip()/"state.bin"
        actual = sha256(state.read_bytes()).hexdigest()
        if ref is not None and ref!=actual:
            raise RuntimeError(f"checkpoint differs for {binary}")
        print(binary,actual,flush=True)
        ref = actual


if __name__=="__main__":
    if len(sys.argv)!=7:
        raise SystemExit(__doc__)
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    smoke(*(Path(arg).resolve() for arg in sys.argv[1:]))
