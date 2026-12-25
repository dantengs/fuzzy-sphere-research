from pathlib import Path
import json
import sys
sys.path.insert(0, '/nfs/work/researcher/dqcp_production_20261212.oCWNFh/release/src')
from frontend.archive import read

root = Path('/nfs/work/researcher/dqcp_production_20261212.oCWNFh/timing')
for n in (8, 12, 16, 20, 24):
    base = root / f'timing_N{n}_g0p5' / 'chain-0'
    ck = base / 'checkpoints'
    if not (ck / 'latest').exists():
        continue
    state_path = ck / (ck / 'latest').read_text().strip() / 'state.bin'
    arrays = read(state_path)
    parts = sorted(((k, v.nbytes, list(v.shape)) for k, v in arrays.items()), key=lambda x: -x[1])
    seg = list((ck / 'segments').glob('*.bin'))
    print(json.dumps({'n':n,'state_bytes':state_path.stat().st_size,'top':parts[:6], 'segments':[(p.stat().st_size) for p in seg], 'input_bytes':(base / 'input.bin').stat().st_size}))
