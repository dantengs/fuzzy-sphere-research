"""Reopen P, Q and F from kept generations under the newly audited release."""
import sys,os
from pathlib import Path
from frontend import blind,protocol,seals,archive
base=Path(sys.argv[1])
assert __debug__ and archive.digest(base/'cleanup.json')=='cbb64d62efc3506ab9267195c5d0beb674d0832204837830d5e4b78d4eaf92f8'
rows={}
for n,pin in [(8,'79c40c8fc067c9e54702c3137d8e83f043551a7a46a59b77e9f69ed36d0b7f97'),(12,'ac0ef5177d40f951e10a023931d6181052f7d81aab7c96ce0277b301b85c52ca')]:
    root=base/f'n{n}'
    f=blind.read_results(root/'results',pin)
    q=f['policy']
    for stage,freeze,doc,prefix in [('pilot',q['pilot_sha256'],q,'pilot_'),('production',f['plan_sha256'],f,'')]:
        spec,curves,sources,diagnostics=protocol.observations(root/stage,freeze,stage)
        for key,data in [('curves',seals.pack(curves)),('sources',sources),('diagnostics',diagnostics)]:
            assert archive.canon(data)==archive.canon(doc[prefix+key]),(n,stage,key)
        if stage=='production':
            assert spec==q and archive.canon(blind.evaluate(spec,curves))==archive.canon(f['channels'])
        rows[str(n)+'_'+stage]=sum(map(len,sources.values()))
        print('PASS',n,stage,freeze,flush=True)
assert sum(rows.values())==126
out=base/'retained.json'
assert not out.exists()
archive.write_json(out,dict(counts=rows,matched=True,job=os.environ['SLURM_JOB_ID'],git='96b6f3d'))
