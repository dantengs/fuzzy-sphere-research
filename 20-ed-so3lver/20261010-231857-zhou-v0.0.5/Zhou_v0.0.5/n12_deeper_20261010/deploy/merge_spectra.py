"""Join disjoint block directories without rewriting producer metadata or vectors."""
import argparse,hashlib,json,os
from pathlib import Path
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()
def checked(path):
    data=path/'payload.jls';value=sha(data)
    if value!=(path/'sha256.txt').read_text().strip():raise RuntimeError(f'SHA differs: {path}')
    return value
def main():
    ap=argparse.ArgumentParser();ap.add_argument('common',type=Path);ap.add_argument('pair00',type=Path);ap.add_argument('pair01',type=Path);a=ap.parse_args()
    run=checked(a.common/'run.ckpt');basis=(a.common/'segment_spaces.ckpt/sha256.txt').read_text().strip()
    rows=[]
    for source,blocks in ((a.pair00,[f's0_s0_L{l}' for l in range(4)]),(a.pair01,[f's0_s1_L{l}' for l in range(3)])):
        if checked(source/'run.ckpt')!=run:raise RuntimeError('Producer run metadata is not byte-identical')
        if (source/'segment_spaces.ckpt/sha256.txt').read_text().strip()!=basis:raise RuntimeError('Different basis sidecar')
        for block in blocks:
            src=source/'blocks'/block;dst=a.common/'blocks'/block
            hashes={name:checked(src/name) for name in ('eig.ckpt','result_h.ckpt')}
            idx=src/'eig.ckpt/index.jls'
            if sha(idx)!=(idx.parent/'index.sha256.txt').read_text().strip():raise RuntimeError('Index digest differs')
            for file in src.rglob('*'):
                if not file.is_file() or any(part.startswith('.pending-') for part in file.relative_to(src).parts):continue
                target=dst/file.relative_to(src);target.parent.mkdir(parents=True,exist_ok=True)
                if target.exists():
                    if not os.path.samefile(file,target) and sha(file)!=sha(target):raise RuntimeError('Refuse changed merge destination')
                else:os.link(file,target)
            rows.append(dict(block=block,actual_producer_root=str(source),payload_sha256=hashes))
    report=dict(status='merged_disjoint_blocks_without_metadata_rewrite',run_sha256=run,basis_sha256=basis,blocks=rows)
    path=a.common/'merge_provenance.json';text=json.dumps(report,indent=2)+'\n'
    if path.exists():
        if path.read_text()!=text:raise RuntimeError('Merge receipt differs')
    else:path.write_text(text)
    print(json.dumps({'status':report['status'],'blocks':len(rows)}))
if __name__=='__main__':main()
