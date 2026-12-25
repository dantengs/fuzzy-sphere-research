"""Preserve 0.3.3 byte-for-byte; extract only reusable numerical primitives."""
from pathlib import Path
import hashlib, json, tarfile, datetime

root = Path(__file__).resolve().parents[2]
old = root / 'beta_v0.3.3'
out = root / 'beta_v0.3.4'
audit = Path(__file__).resolve().parent
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
frozen = json.loads((old / 'FROZEN_SOURCE_MANIFEST.json').read_text())
assert all(sha(old / x['path']) == x['sha256'] for x in frozen['files'])
assert not out.exists(), 'Refuse to overwrite a candidate version'
archive = audit / 'beta_v0.3.3_before_cleanup.tar.gz'
assert not archive.exists()
files = sorted(p for p in old.rglob('*') if p.is_file())
records = [{'path': p.relative_to(old).as_posix(), 'sha256': sha(p),
            'bytes': p.stat().st_size} for p in files]
with tarfile.open(archive, 'w:gz', compresslevel=1) as tf:
    for p in files:
        tf.add(p, arcname='beta_v0.3.3/' + p.relative_to(old).as_posix(), recursive=False)
with tarfile.open(archive) as tf:
    for r in records:
        assert hashlib.sha256(tf.extractfile('beta_v0.3.3/' + r['path']).read()).hexdigest() == r['sha256']
receipt = {'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
           'source': str(old), 'original_frozen_manifest_verified_files': len(frozen['files']),
           'archive': archive.name, 'archive_sha256': sha(archive), 'files': records}
(audit / 'BASELINE_SNAPSHOT.json').write_text(json.dumps(receipt, indent=2), encoding='utf-8')
(out / 'src').mkdir(parents=True)
(out / 'test').mkdir()
(out / 'VERSION').write_text('beta_v0.3.4\n')

# Reuse the old StateSet, vector/block actions, K^dagger K and small-K projection.
# Do not import the old eigensolver, experiment runners, or full-basis pipeline.
core = old / 'packages/FuzzySphereCore/src'
state = (core / 'solvers.jl').read_text(encoding='utf-8').split('function _residuals')[0]
ops = (core / 'operators.jl').read_text(encoding='utf-8')
ops = ops[ops.index('"""Batched action'):ops.index('"""CSR action')]
conf = (core / 'conformal.jl').read_text(encoding='utf-8')
conf = conf[conf.index('"""Strict energy lowering'):]
(out / 'src/primitives.jl').write_text(state + '\n' + ops + '\n' + conf, encoding='utf-8')
adapter = (old / 'research/so5_exactl_reduction_20260921/arpack_adapter.jl').read_text(encoding='utf-8')
adapter = adapter.replace('using FuzzySphereCore: StateSet', 'using ..MinimalCFT: StateSet')
adapter = adapter.replace('nev=8,tol=', 'nev,tol=')
(out / 'src/arpack.jl').write_text(adapter, encoding='utf-8')
print(json.dumps({'baseline_files_verified': len(records), 'archive_bytes': archive.stat().st_size,
                  'candidate': str(out)}))
