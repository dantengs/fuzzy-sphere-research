import hashlib
import json
from pathlib import Path
import zipfile

root = Path(__file__).resolve().parents[2]
review = Path(__file__).resolve().parent
records = json.loads((review / 'release_index.json').read_text(encoding='utf-8-sig'))
results = []
for record in records:
    version = record['version']
    folder = root / version
    paths = set()
    for line in (folder / 'SHA256SUMS').read_text(encoding='utf-8-sig').splitlines():
        digest, name = line.split(maxsplit=1)
        name = name.lstrip('*')
        assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == digest, name
        paths.add(name)
    actual = {p.relative_to(folder).as_posix() for p in folder.rglob('*') if p.is_file()}
    assert actual == paths | {'SHA256SUMS'}, (actual - paths, paths - actual)
    archive = review / (version + '.zip')
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == record['archive_sha256']
    with zipfile.ZipFile(archive) as z:
        expected = {version + '/' + p for p in actual}
        assert set(z.namelist()) == expected
        for name in z.namelist():
            assert z.read(name) == (root / name).read_bytes(), name
    results.append({'version': version, 'manifest_files_verified': len(paths),
                    'archive_files_verified': len(actual), 'status': 'PASS',
                    'archive_sha256': record['archive_sha256']})
(review / 'verification.json').write_text(json.dumps(results, indent=2) + '\n', encoding='utf-8')
print(json.dumps(results, indent=2))
