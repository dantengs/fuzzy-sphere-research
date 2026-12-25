"""Optional reconstruction from the public arXiv sources, with the archived checksums."""
from pathlib import Path
import hashlib,json,tarfile,io,urllib.request
def verify(b,name,manifest):
    if hashlib.sha256(b).hexdigest()!=manifest[name]:
        raise ValueError('Version or hash mismatch: '+name)
def fetch():
    manifest=json.loads(Path('sources.json').read_text())
    for file,paper in [('spectra.tar.gz','2504.00842'),('ope.tar.gz','2602.04958')]:
        p=Path(file)
        if p.exists():b=p.read_bytes()
        else:
            with urllib.request.urlopen('https://arxiv.org/src/'+paper,timeout=90) as r:b=r.read()
        verify(b,file,manifest)
        if not p.exists():p.write_bytes(b)
        with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as t:
            for key in manifest:
                if not key.endswith(('.pdf','.m')) or key.endswith('.m')!=(file=='ope.tar.gz'):continue
                parts=key.replace(chr(92),'/').split('/')
                assert parts==['OPECoefficientsMatrix.m'] or (len(parts)==2 and parts[0]=='Figs' and parts[1].startswith('3D') and ':' not in parts[1])
                buf=t.extractfile('/'.join(parts)).read()
                verify(buf,key,manifest)
                out=Path(*parts)
                if out.exists():verify(out.read_bytes(),key,manifest)
                else:
                    out.parent.mkdir(exist_ok=True)
                    out.write_bytes(buf)
if __name__=='__main__':fetch()

