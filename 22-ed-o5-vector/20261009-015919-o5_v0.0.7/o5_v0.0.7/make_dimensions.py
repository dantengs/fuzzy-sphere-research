from pathlib import Path
import hashlib
import json
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'o5_v0.0.1'))
from count_irreps import weights
from objective import CHANNELS
result={}
for n in range(5,11):
    w=weights(n)
    result[str(n)]={name:w.get((2*L,q1,q2,p),0)-w.get((2*L+2,q1,q2,p),0)
                    for name,L,q1,q2,p,c2,count in CHANNELS}
    assert all(v>0 for v in result[str(n)].values())
    print(n,result[str(n)],flush=True)
source=HERE.parent/'o5_v0.0.1/count_irreps.py'
(HERE/'dimensions.json').write_text(json.dumps({'dimensions':result,'count_source_sha256':hashlib.sha256(source.read_bytes()).hexdigest()},indent=2)+'\n')
