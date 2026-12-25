"""Lossless N=10 spectrum extraction; never assigns KK primary identities."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path

ROOT = Path('/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830')
DISCRETE = ((1, 1, 1), (1, 1, -1), (1, -1, 0), (-1, -1, 1), (-1, -1, -1))
LABELS = [(p, a, b, x, r) for p in (1, -1) for a, b, x in DISCRETE for r in (1, -1)]
LABEL_FIELDS = ('particle_hole', 'cartan_x1', 'cartan_x2', 'exchange_x', 'rotation_y')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def manifest(text):
    pairs = [line.split(maxsplit=1) for line in text.splitlines() if line.strip()]
    require(all(len(p) == 2 for p in pairs), 'malformed manifest')
    result = {p[1]: p[0] for p in pairs}
    require(len(result) == len(pairs), 'duplicate manifest paths')
    return result


def metadata(path):
    pairs = [line.split('=', 1) for line in path.read_text().splitlines()]
    require(all(len(p) == 2 for p in pairs), f'malformed metadata: {path}')
    result = dict(pairs)
    require(len(result) == len(pairs), f'duplicate metadata: {path}')
    return result


def validate_sector(rows, sector):
    require(len(rows) == 50, f'sector {sector}: expected 50 states')
    require(sorted(int(r['state_index']) for r in rows) == list(range(1, 51)), 'state keys')
    for r in rows:
        require(int(r['nm']) == 10 and int(r['sector_index']) == sector, 'N/sector identity')
        require(tuple(int(r[k]) for k in LABEL_FIELDS) == LABELS[sector - 1], 'sector labels')
        for k in ('energy', 'l2', 'c2', 'h_residual'):
            require(math.isfinite(float(r[k])), f'nonfinite {k}')
        require(0 <= float(r['h_residual']) <= 5e-7, 'Hamiltonian residual gate')
        require(int(r['basis_dimension']) > 0, 'basis dimension')


def collect(root):
    reuse_path = root / 'project/docs/clusterseu_20260904_batch01_reuse.sha256'
    reuse_bytes = reuse_path.read_bytes()
    require(digest(reuse_bytes) == 'da545761216a29bb99515bb8cec4f3f502970d0756587f072e66a685a2109459',
            'reuse manifest pin')
    reuse = manifest(reuse_bytes.decode())
    all_rows, sources = [], []
    for s in range(1, 21):
        if s <= 12:
            directory = root / 'results/nm10_spectrum/sectors'
        elif s == 13:
            directory = root / 'results/clusterseu_cal_20260903T160439Z_intel_n10_spectrum_s13'
        else:
            directory = root / f'results/clusterseu_prod_20260904_batch01_spec_s{s}'
        path = directory / f'sector_{s:02d}.csv'
        data = path.read_bytes()
        sha = digest(data)
        if s <= 13:
            require(reuse[str(path.relative_to(root))] == sha, f'prior CSV hash: {path}')
        else:
            success = metadata(directory / 'SUCCESS')
            require(success == metadata(directory / 'VALIDATED'), 'completion markers disagree')
            require(success['kind'] == 'spectrum' and success['sector'] == str(s), 'marker identity')
            exit_meta = metadata(directory / 'exit.meta')
            require(exit_meta['exit_code'] == '0' and exit_meta['validation_status'] == 'PASS', 'exit gate')
            raw_manifest = (directory / 'sha256.txt').read_bytes()
            require(digest(raw_manifest) == success['manifest_sha256'], 'manifest hash gate')
            require(manifest(raw_manifest.decode())[path.name] == sha, 'CSV hash gate')
        rows = list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
        validate_sector(rows, s)
        for row in rows:
            row['raw_key'] = f"nm10_s{s:02d}_k{int(row['state_index']):02d}"
            row['source_path'] = str(path)
            row['source_sha256'] = sha
        all_rows.extend(rows)
        sources.append({'sector': s, 'path': str(path), 'sha256': sha, 'rows': len(rows)})
    require(len(all_rows) == len({r['raw_key'] for r in all_rows}) == 1000, 'lossless key coverage')
    return all_rows, sources


def normalize(rows):
    rows = sorted(rows, key=lambda r: (float(r['energy']), int(r['sector_index']), int(r['state_index'])))
    def pick(ell, c2, parity, minimum_energy=-math.inf):
        candidates = [r for r in rows if int(r['ell']) == ell and
                      abs(float(r['c2']) - c2) < 8e-4 and int(r['particle_hole']) == parity
                      and float(r['energy']) > minimum_energy]
        require(bool(candidates), 'missing calibration/anchor candidate')
        return candidates[0]
    vacuum = rows[0]
    require(int(vacuum['ell']) == 0 and abs(float(vacuum['c2'])) < 8e-4
            and int(vacuum['particle_hole']) == 1, 'vacuum quantum numbers')
    e0 = float(vacuum['energy'])
    current = pick(1, 3, 1)
    require(float(current['energy']) > e0, 'positive calibration gap')
    alpha = 2 / (float(current['energy']) - e0)
    for r in rows:
        r.update(energy_gap=float(r['energy']) - e0,
                 delta=alpha * (float(r['energy']) - e0),
                 calibration='current_delta_2', kk_status='not_computed_at_N10',
                 model_id='so5_dqcp_sp4_half_filled', u0=1.0, v0=-0.9437)
    anchors = {'vacuum': vacuum, 'phi_candidate': pick(0, 2, -1),
               'S_candidate': pick(0, 0, 1, e0 + 2e-7),
               'tensor14_candidate': pick(0, 5, 1), 'current_anchor': current,
               'stress_holdout': pick(2, 0, 1)}
    require(abs(anchors['stress_holdout']['delta'] - 3) < 0.05, 'stress holdout normalization gate')
    return rows, {name: {'raw_key': r['raw_key'], 'energy': float(r['energy']), 'delta': r['delta']}
                  for name, r in anchors.items()}, alpha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=ROOT)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    require(args.root.resolve() == ROOT, 'unexpected project root')
    require(args.out.parent.resolve() == ROOT / 'results' and
            args.out.name.startswith('clusterseu_analysis_') and not args.out.exists()
            and not args.out.is_symlink(), 'output must be a new scoped analysis directory')
    rows, sources = collect(args.root)
    rows, anchors, alpha = normalize(rows)
    report = {'status': 'PASS', 'model_id': 'so5_dqcp_sp4_half_filled',
              'N_orb': 10, 'N_flavour': 4, 'N_e': 20, 'single_particle_states': 40,
              'sectors': 20, 'raw_states': len(rows), 'energy_deduplication': False,
              'max_h_residual': max(float(r['h_residual']) for r in rows),
              'alpha_current': alpha, 'anchors': anchors, 'sources': sources,
              'kk_status': 'not_computed_at_N10',
              'identity_note': 'Anchor selection is a quantum-number/energy rule, not KK primary identification.',
              'parameter_provenance': 'Frozen batch01 model/worker contract; raw sector CSV omits u0/v0.'}
    args.out.mkdir()
    path = args.out / 'nm10_spectrum_normalized_lossless.csv'
    with path.open('x', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    report['normalized_sha256'] = digest(path.read_bytes())
    with (args.out / 'validation.json').open('x') as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write('\n')
    print(json.dumps({k: v for k, v in report.items() if k != 'sources'}, indent=2, allow_nan=False))
    print(f'OUTPUT={args.out}')


if __name__ == '__main__':
    main()
