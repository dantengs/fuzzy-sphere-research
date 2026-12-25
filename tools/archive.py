"""Check the source inventory and reconstruct historical cluster source paths only."""
import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path, PurePosixPath, PureWindowsPath
import re
from shutil import copyfile

BASE = Path(__file__).resolve().parents[1]


def table(name):
    with (BASE / 'index' / (name + '.csv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def safe(root, name):
    parts = PurePosixPath(name)
    if not name or parts.as_posix() != name or name == '.' or PureWindowsPath(name).anchor or parts.is_absolute() or '..' in parts.parts or ':' in name or '\\' in name:
        raise ValueError('unsafe path ' + name)
    path = root.joinpath(*parts.parts)
    if path.resolve() != path.absolute():
        raise ValueError('unexpected redirection ' + name)
    return path


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_manifest():
    hashes = {}
    with (BASE / "SHA256SUMS").open(encoding="utf8") as f:
        for line in f:
            expected, name = line.rstrip("\n").split("  ", 1)
            if name in hashes or not re.fullmatch("[a-f0-9]{64}", expected):
                raise ValueError("bad checksum record " + name)
            path = safe(BASE, name)
            if digest(path) != expected:
                raise ValueError("checksum mismatch " + name)
            hashes[name] = expected
    print(f"OK  {len(hashes)} entries in SHA256SUMS")
    return hashes


def verify():
    hashes = check_manifest()
    records = table('files')
    local = {}
    groups = Counter()
    for r in records:
        name = r['path']
        path = BASE / name
        if name in local or hashes.get(name) != r['sha256'] or path.stat().st_size != int(r['bytes']):
            raise ValueError('source mismatch ' + name)
        local[name] = r['sha256']
        groups[name.split('/')[0] + '/' + name.split('/')[1]] += 1
    for r in table('stages'):
        if groups.pop(r['stage'], 0) != int(r['files']) or not safe(BASE, r['entry'].removesuffix('/')).exists():
            raise ValueError('stage mismatch ' + r['stage'])
    if groups:
        raise ValueError('unknown stages ' + str(groups))
    for row in table('supplement'):
        name = row['path']
        if (name in local or hashes.get(name) != row['sha256']
                or (BASE / name).stat().st_size != int(row['bytes'])):
            raise ValueError('supplement mismatch ' + name)
        local[name] = row['sha256']
    with (BASE / 'index/documents.csv').open(encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f):
            if local.get(row['path']) != row['sha256']:
                raise ValueError('document index mismatch ' + row['path'])
    with (BASE / '25-ed-development/paths.csv').open(encoding='utf8', newline='') as f:
        for row in csv.DictReader(f):
            if row['file_in_repository'] not in hashes:
                raise ValueError('missing ED source ' + row['file_in_repository'])
    mapped = {}
    for r in table('deployments'):
        name = r['relative_path']
        if name in mapped or local[r['archive_path']] != r['sha256']:
            raise ValueError('deployment mismatch ' + name)
        mapped[name] = r['sha256']
    print(f'OK  {len(local)} inventoried files, {len(set(local.values()))} distinct contents, '
          f'{len(mapped)} deployment paths')
    return mapped


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='cmd', required=True)
    sub.add_parser('verify', help='verify every archived member and mapped hash')
    sub.add_parser('list', help='list historical project names')
    new = sub.add_parser('restore', help='copy selected source files to a NEW directory')
    new.add_argument('target', type=Path)
    new.add_argument('project', nargs='+', help='project names from list, or all for every project')
    args = parser.parse_args()
    rows = table('deployments')
    counts = Counter(r['relative_path'].split('/')[0] for r in rows)
    if args.cmd == 'list':
        for key, count in sorted(counts.items()):
            print(key, count)
        return
    mapped = verify()
    if args.cmd == 'verify':
        return
    names = set(counts) if args.project == ['all'] else set(args.project)
    unknown = names.difference(counts)
    if unknown:
        parser.error('unknown project(s) ' + ', '.join(sorted(unknown)))
    dst = args.target.absolute()
    if dst.exists() or dst.is_symlink():
        parser.error('target must be a new directory')
    dst.mkdir(parents=True, exist_ok=False)
    dst = dst.resolve()
    total = 0
    for row in rows:
        name = row['relative_path']
        if name.split('/')[0] not in names:
            continue
        source = safe(BASE, row['archive_path'])
        dest = safe(dst, name)
        dest.parent.mkdir(parents=True, exist_ok=True)
        copyfile(source, dest)
        if digest(dest) != mapped[name]:
            raise ValueError('copy mismatch ' + name)
        total += 1
    print(f'OK  {total} verified source files copied to {dst}')


if __name__ == '__main__':
    main()

