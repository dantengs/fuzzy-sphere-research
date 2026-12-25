"""Read existing cluster CSV spectra; perform no eigensolves or remote writes."""
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

root = Path('/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results')
records, errors = [], []
for path in root.rglob('*spectrum*.csv'):
    if path.stat().st_size > 20_000_000:
        continue
    try:
        with path.open() as stream:
            reader = csv.DictReader(stream)
            if not {'nm', 'u0', 'v0', 'energy', 'ell', 'so5_rep', 'particle_hole'}.issubset(reader.fieldnames or []):
                continue
            rows = list(reader)
        groups = defaultdict(list)
        for row in rows:
            groups[(int(row['nm']), -float(row['v0']) / float(row['u0']))].append(row)
        for (n, g), group in groups.items():
            e0 = min(float(row['energy']) for row in group)
            singlets = [row for row in group if row['so5_rep'] == '1' and row['ell'] == '0'
                        and float(row['particle_hole']) > 0 and float(row['energy']) > e0 + 1e-6]
            currents = [row for row in group if row['so5_rep'] == '10' and row['ell'] == '1'
                        and float(row['particle_hole']) > 0]
            if not singlets or not currents:
                continue
            es = min(float(row['energy']) for row in singlets)
            ej = min(float(row['energy']) for row in currents)
            records.append(dict(N=n, g=g, E0=e0, ES=es, EJ=ej,
                                DeltaS=2 * (es-e0) / (ej-e0), source=str(path),
                                sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                                status='historical parity-labelled spectrum; no new Hamiltonian or blind-primary acceptance'))
    except (OSError, ValueError, KeyError, ZeroDivisionError) as exc:
        errors.append(dict(path=str(path), error=str(exc)))
print(json.dumps(dict(root=str(root), records=records, errors=errors)))
