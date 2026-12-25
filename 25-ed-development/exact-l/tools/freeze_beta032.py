from pathlib import Path
import shutil, hashlib, json, csv
root=Path(__file__).resolve().parents[1]
src=root/'beta_v0.3.0'; dst=root/'beta_v0.3.2'
if dst.exists(): raise SystemExit('Destination exists; refuse to overwrite release')
allowed={'.jl','.py','.wls','.wl','.md','.toml','.json','.csv','.sbatch','.sh','.txt'}
manifest=[]
for p in sorted(src.rglob('*')):
    if not p.is_file() or '.git' in p.parts or '__pycache__' in p.parts: continue
    if p.suffix not in allowed and p.name not in {'VERSION','.gitignore','.gitattributes'}: continue
    rel=p.relative_to(src)
    target=dst/rel; target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copy2(p,target)
    manifest.append(dict(path=rel.as_posix(),source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size))
(dst/'VERSION').write_text('beta_v0.3.2\n')
(dst/'SOURCE_MANIFEST.json').write_text(json.dumps(dict(source=str(src),version='beta_v0.3.2',files=manifest,
    note='Source and text evidence snapshot; numerical payloads, archives, environments omitted. VERSION deliberately updated.'),indent=2))
with (src/'research/all_so_blocks_N9_N12_20260921/all_blocks.csv').open(encoding='utf-8-sig',newline='') as f:
    rows=[r for r in csv.DictReader(f) if r['N']=='10']
out=dst/'results/N10_preparation';out.mkdir(parents=True)
with (out/'SO5_dimensions_N10.csv').open('w',newline='',encoding='utf-8-sig') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print(json.dumps(dict(source_files=len(manifest),bytes=sum(x['bytes'] for x in manifest),N10_rows=len(rows),
    selected=[r for r in rows if r['SO5_irrep_dimension'] in ['1','5','14']]),ensure_ascii=False,indent=2))
