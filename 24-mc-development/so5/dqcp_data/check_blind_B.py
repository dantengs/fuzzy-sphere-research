from pathlib import Path
import sys,json,numpy as np
from frontend import config,protocol,archive
root=Path(sys.argv[1])/'pilot'
spec=protocol.load(root/'release/plan.json')
print('planned',spec['inputs']['pilot'][0])
for label,cfg in spec['configs'].items():
 p=root/'runs'/label/'chain-0'
 m=protocol.load(p/'input.json')
 b=config.tensors(cfg)
 payload,problem,run,hashes=config.encode(cfg,b)
 print(label,cfg==m['config'],m['numpy'],archive.sha256(payload).hexdigest(),m['input_sha256'])
 a=archive.read(p/'input.bin')
 print([(k,np.max(np.abs(a[k]-b[k])),(a[k]!=b[k]).sum())for k in b if hashes[k]!=m['arrays'][k]])
 print('prescanned',spec['inputs'][label][0]==archive.sha256(payload).hexdigest())
