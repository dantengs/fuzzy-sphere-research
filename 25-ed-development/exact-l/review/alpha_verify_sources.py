"""Compare Git source bytes allowing only Windows CRLF versus LF conversion."""
from pathlib import Path
import hashlib
import json
import sys

root=Path(sys.argv[1])
for version in ('baseline','optimized'):
    code=root/version
    verified=[]
    for line in (code/'production.sha256').read_text().splitlines():
        expected,path=line.split('  ',1)
        data=(code/path).read_bytes()
        normalized=hashlib.sha256(data.replace(b'\r\n',b'\n')).hexdigest()
        if normalized!=expected:
            raise SystemExit(f'Source content mismatch: {version}/{path}')
        verified.append(dict(path=path,git_lf_sha256=expected,
            deployed_raw_sha256=hashlib.sha256(data).hexdigest(),crlf_lines=data.count(b'\r\n')))
    (code/'production_verified.json').write_text(json.dumps(verified,indent=2))
    print(f'{version}: {len(verified)} source files match frozen Git content; raw hashes recorded')
