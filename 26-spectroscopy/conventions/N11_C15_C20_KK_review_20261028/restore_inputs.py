"""Restore ONLY six checksum-bound checkpoints into this review package.

Default is a read-only inventory. --restore is explicit and is NOT invoked by
the sbatch. No original production files, symlinks or archive are modified.
"""
from pathlib import Path, PurePosixPath
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import tempfile

ROOT=Path(__file__).resolve().parent
PREFIX='Tcc_XY_Missing_20261017/stageB/half/N11/'

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(16*1024*1024),b''):h.update(b)
    return h.hexdigest()

def destinations(inventory):
    out={}
    for member,expected in inventory['archive_members'].items():
        assert member.startswith(PREFIX)
        rel=PurePosixPath(member[len(PREFIX):])
        assert not rel.is_absolute() and '..' not in rel.parts
        dest=ROOT/'restored_inputs'/Path(*rel.parts)
        if os.path.commonpath([str(ROOT.resolve()),str(dest.resolve())])!=str(ROOT.resolve()):
            raise RuntimeError('Restore destination escapes isolated review package')
        out[member]=(dest,expected)
    assert len(out)==12
    return out

def inspect(inventory,verify=False):
    entries=[]
    for member,(p,expected) in destinations(inventory).items():
        exists=p.is_file() and not p.is_symlink()
        ok=exists and (not verify or digest(p)==expected)
        entries.append(dict(member=member,path=str(p),exists=exists,sha_verified=bool(ok and verify)))
    return entries

def restore(inventory):
    archive=Path(inventory['archive'])
    if not archive.is_file():raise RuntimeError('NAS archive unavailable')
    if archive.stat().st_size!=inventory['archive_bytes']:raise RuntimeError('Archive size changed')
    side=Path(str(archive)+'.sha256')
    if side.read_text().strip()!=inventory['archive_sha_record']:raise RuntimeError('Archive SHA record changed')
    targets=destinations(inventory)
    needed={m:(p,h) for m,(p,h) in targets.items() if not p.is_file()}
    for m,(p,h) in targets.items():
        if p.exists() and (p.is_symlink() or digest(p)!=h):raise RuntimeError('Existing input mismatch: '+str(p))
    if not needed:return
    reserve=sum(inventory['pruned_payload_bytes'].values())+4*1024**3
    if shutil.disk_usage(ROOT).free<reserve:raise RuntimeError('Insufficient disk for isolated restoration (~90 GiB)')
    ROOT.joinpath('restored_inputs').mkdir(exist_ok=True)
    # Extraction uses streaming reads and an exact allow-list; no extractall,
    # symlink following, archive-controlled destinations, or RAM-sized buffers.
    process=subprocess.Popen(['zstd','-q','-dc',str(archive)],stdout=subprocess.PIPE)
    complete=False
    try:
        with tarfile.open(fileobj=process.stdout,mode='r|') as archive_stream:
            for item in archive_stream:
                member=item.name.removeprefix('./')
                if member not in needed:continue
                if not item.isfile():raise RuntimeError('Expected regular file: '+member)
                dest,expected=needed[member]
                if dest.exists():raise RuntimeError('Refuse overwrite: '+str(dest))
                dest.parent.mkdir(parents=True,exist_ok=True)
                fd,tmp=tempfile.mkstemp(prefix='.restore-',dir=dest.parent)
                h=hashlib.sha256()
                try:
                    with os.fdopen(fd,'wb') as f,archive_stream.extractfile(item) as src:
                        for block in iter(lambda:src.read(16*1024*1024),b''):f.write(block);h.update(block)
                        f.flush();os.fsync(f.fileno())
                    if h.hexdigest()!=expected:raise RuntimeError('Archive member SHA mismatch: '+member)
                    os.chmod(tmp,0o444);os.replace(tmp,dest)
                finally:
                    if os.path.exists(tmp):os.unlink(tmp)
                print('RESTORED_SHA_PASS',member,flush=True)
                del needed[member]
                if not needed:complete=True;break
        if not complete:raise RuntimeError('Missing selected members: '+str(list(needed)))
    finally:
        # The selected members may precede the end of the 725 GiB archive.
        # Stop only this private decompressor after all required hashes pass.
        if process.poll() is None:process.terminate()
        process.wait();process.stdout.close()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--restore',action='store_true')
    ap.add_argument('--verify',action='store_true');ap.add_argument('--require-restored',action='store_true')
    args=ap.parse_args()
    inv=json.loads((ROOT/'cluster_inventory.json').read_text(encoding='utf-8'))
    if args.restore:restore(inv)
    entries=inspect(inv,args.verify or args.require_restored or args.restore)
    ready=all(x['sha_verified'] for x in entries)
    record=dict(ready=ready,entries=entries,original_paths_modified=False,
                new_eigensolve=False,restore_was_requested=args.restore)
    print(json.dumps(record,ensure_ascii=False,indent=2))
    if args.require_restored and not ready:raise SystemExit('RESTORE_REQUIRED: no eigen-solve fallback')
    if args.restore:
        (ROOT/'restoration_receipt.json').write_text(json.dumps(record,indent=2),encoding='utf-8')

if __name__=='__main__':main()
