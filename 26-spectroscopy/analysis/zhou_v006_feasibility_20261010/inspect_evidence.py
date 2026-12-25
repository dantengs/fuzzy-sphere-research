"""Read existing receipts only; no solver, Slurm submission, or source mutation."""
import csv
import hashlib
import json
import subprocess
from collections import defaultdict
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def git(*args):
    return subprocess.check_output(['git', *args], cwd=ROOT, text=True).strip()

def source_tree(root, canonical):
    files = list(root.rglob('*.jl'))
    files = sorted(files, key=lambda p:p.relative_to(root).as_posix()) if canonical else sorted(files)
    body = '\n'.join(p.relative_to(root).as_posix()+':'+sha(p) for p in files)
    return hashlib.sha256(body.encode()).hexdigest()

base = ROOT / 'zhou_v0.0.5/n12_gstar_20261008/receipts/completion_20261010'
summary = json.loads((base / 'final_summary.json').read_text(encoding='utf-8-sig'))
primary = ROOT / 'zhou_v0.0.5/n12_extended_20261010/receipts/completion_3243_3244/primary/summary.json'
cal = json.loads(primary.read_text(encoding='utf-8-sig'))['calibration']
e0 = min(float(r['energy']) for r in csv.DictReader((base / 'inventory/integer_00.tsv').open(), delimiter='\t'))
groups = defaultdict(list)
for name in ['integer_00.tsv', 'integer_01.tsv']:
    with (base / 'inventory' / name).open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            groups[(int(row['sA']), int(row['sB']), int(row['L']))].append(row)
blocks = []
for key, rows in sorted(groups.items()):
    counts = defaultdict(int)
    for row in rows:
        counts[round(float(row['C2_expectation']))] += 1
    blocks.append(dict(pair=list(key[:2]), L=key[2], count=len(rows),
        maximum_delta=cal['alpha'] * (max(float(r['energy']) for r in rows) - e0),
        C2_counts=dict(sorted(counts.items()))))
resources = json.loads((base / 'resources.json').read_text(encoding='utf-8-sig'))
ext = ROOT / 'zhou_v0.0.5/n12_extended_20261010/receipts/completion_3243_3244/resources_3243.json'
ext_resources = json.loads(ext.read_text(encoding='utf-8-sig'))
cpu_root = ROOT / 'n11_cpu_opt_20261010'
def candidate_code_identity(canonical):
    body = source_tree(cpu_root/'production/code',canonical)+'|import='+sha(cpu_root/'migration/CheckpointImport.jl')
    return hashlib.sha256(body.encode()).hexdigest()
result = dict(timestamp_local=datetime.now().astimezone().isoformat(),
    mode='existing_evidence_analysis_only_no_jobs_submitted',
    branches={b:git('rev-parse', b) for b in ['codex/zhou-v0.0.5','codex/zhou-n11-cpu-opt']},
    inherited_v005_paths_differ=bool(git('diff','--name-only','codex/zhou-v0.0.5','codex/zhou-n11-cpu-opt','--','Zhou_v0.0.5')),
    python_path_order_portability=dict(canonical_POSIX_candidate=candidate_code_identity(True),
        native_Windows_sorted_Path_candidate=candidate_code_identity(False),
        canonical_POSIX_reference=source_tree(cpu_root/'reference/production/code',True),
        native_Windows_sorted_Path_reference=source_tree(cpu_root/'reference/production/code',False)),
    N=12,g=summary['g'],saved_integer_count=sum(b['count'] for b in blocks),blocks=blocks,
    memory_GiB=dict(old3101_sampled_aggregate_RSS=resources['peak_sampled_aggregate_rss_bytes']/2**30,
        old3101_wait4_individual_max_RSS=resources['wait4_maxrss_kib']/2**20,
        old3243_slurm_maximum_task_RSS=ext_resources['slurm_maximum_task_rss_bytes']/2**30),
    evidence_sha256={str(p.relative_to(ROOT)):sha(p) for p in [primary, ext, base/'final_summary.json', base/'resources.json',
        ROOT/'n11_cpu_opt_20261010/receipts/lowN-3269/scientific_acceptance.toml']})
(OUT/'evidence_inventory.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,ensure_ascii=False,indent=2))
