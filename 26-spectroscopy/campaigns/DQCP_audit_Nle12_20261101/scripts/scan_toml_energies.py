# 扫描旧代码（alpha/beta/gamma/kimi/exact_l/dmrg/xnode/zhou）TOML/JSON 中的能量数组，登记 N、耦合、扇区。
import csv, os, re, sys, json, tomllib, collections
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
man = list(csv.DictReader(open(A + '/catalog/local_classified.csv', encoding='utf-8-sig')))
KEYS_E = re.compile(r'(?i)^(energies|energy|E|eigenvalues|E0|ground_energy|E_ground|energies_ground|energy_ground|archived_reference_energies)$')
rows = []; seen = set()
def walk(t, ctx, path, meta):
    if isinstance(t, dict):
        m = dict(meta)
        for k, v in t.items():
            kl = k.lower()
            if isinstance(v, (int, float)) and kl in ('n', 'norb', 'nm', 'n_orb', 'nf', 'ne', 'g', 'v0', 'u0', 'coupling', 'l', 'lz', 'dimension', 'dim'):
                m[kl] = v
            if isinstance(v, str) and kl in ('sector', 'model', 'model_id', 'status', 'solver'):
                m[kl] = v
        for k, v in t.items():
            if KEYS_E.match(k) and isinstance(v, (int, float, list)):
                arr = v if isinstance(v, list) else [v]
                arr = [x for x in arr if isinstance(x, (int, float))]
                if arr: rows.append(dict(path=path, key=ctx + '/' + k, n_vals=len(arr), E_min=min(arr), E_list=json.dumps(arr[:12]), **{x: m.get(x) for x in ('n', 'norb', 'nm', 'g', 'v0', 'u0', 'coupling', 'l', 'dimension', 'dim', 'sector', 'model', 'model_id', 'status', 'solver')}))
            elif isinstance(v, (dict, list)):
                walk(v, ctx + '/' + k, path, m)
    elif isinstance(t, list):
        for i, x in enumerate(t[:200]):
            if isinstance(x, (dict, list)): walk(x, ctx + f'[{i}]', path, meta)
FAM = {'alpha', 'beta', 'gamma', 'kimi', 'xnode', 'exact_l', 'dmrg', 'zhou', 'so5fock', 'kproj_atlas', 'zw', 'beta_vs_zw', 'tcc_branch', ''}
n = 0
for r in man:
    p = r['path']; ext = os.path.splitext(p)[1].lower()
    if ext not in ('.toml', '.json') or r['cls'] in ('other_model', 'junk', 'blinded_not_read', 'test_fixture') or r['family'] not in FAM: continue
    if int(r['size']) > 3e7 or r['sha256'] in seen: continue
    if re.search(r'(?i)resources|Manifest|Project\.toml|task_r\d', os.path.basename(p)): continue
    seen.add(r['sha256']); n += 1
    try:
        t = tomllib.load(open(p, 'rb')) if ext == '.toml' else json.load(open(p, encoding='utf-8'))
    except Exception:
        continue
    N0 = re.findall(r'(?:^|[\\/_\-.])(?:N|n|nm)(\d{1,2})(?=$|[\\/_\-.])', p)
    walk(t, '', p, {'n_path': N0[-1] if N0 else None})
o = pd.DataFrame(rows)
print('scanned', n, 'energy arrays', len(o))
o['N'] = o[['n', 'norb', 'nm']].bfill(axis=1).iloc[:, 0]
o['gabs'] = o[['g', 'v0', 'coupling']].bfill(axis=1).iloc[:, 0]
o.to_csv(A + '/compare/toml_energy_arrays.csv', index=False, encoding='utf-8-sig')
def fam(p):
    for f in ('alpha_0.1.0', 'alpha_0.2.0_forecast', 'alpha_0.2.0', 'alpha_v0.0.1', 'beta_v0.3.0', 'beta_v0.3.2', 'beta_v0.3.3', 'gamma_v0.0.1', 'kimi-ds-gemini', 'kimi-ds', 'gemini_clean', 'legacy_code_backup', 'dqcp_dmrg', 'exact_l', 'review', 'locked', 'xnode', 'zhou', 'Zhou', 'SO5Fock'):
        if f in p: return f
    return 'other'
o['fam'] = o.path.map(fam)
pd.set_option('display.width', 200, 'display.max_rows', 200)
print(o.groupby(['fam', 'N', 'gabs'], dropna=False).agg(n=('n_vals', 'size'), Emin=('E_min', 'min'), key=('key', 'first')).reset_index().to_string()[:9000])
