"""Make route-specific, byte-identical copies of the two independent submissions."""
from pathlib import Path
import hashlib, json, csv
h=lambda b:hashlib.sha256(b).hexdigest()
root=Path(__file__).resolve().parent
base=root.parent
cod=base/'mc_codex_replication'
prev=base/'mc_gemini_refit'
out=root/'receipts'
out.mkdir(exist_ok=True)
manifest=json.loads((cod/'audit'/'submissions.json').read_text())
assert h((cod/'audit'/'submissions.json').read_bytes())=='6aa2f38980350f55ab6616e857efbc855b4b20200d60fe200f9ea1663f072b6f'
with (cod/'audit'/'ordered_differences.csv').open(encoding='utf8') as f:
    cases=[r for r in csv.DictReader(f) if abs(float(r['residual_delta']))>.1]
for a in 'AB':
    ws=base/'mc_panel_independent'/a
    dest=ws/'codex_submission'
    assert not dest.exists()
    files={}
    for name,hsh in manifest.items():
        if not name.startswith(a+'/'):continue
        rel=name[2:]
        path=dest/rel
        assert path.resolve().is_relative_to(dest.resolve())
        b=(cod/name).read_bytes()
        assert h(b)==hsh
        path.parent.mkdir(exist_ok=True,parents=True)
        path.write_bytes(b)
        assert h(path.read_bytes())==hsh
        files[rel]=hsh
    review=(dest/'REPORT.md').read_bytes()
    for name in ['fit_v2.py',f'{a}_refit.txt','solver_status.json']:
        assert (ws/'refit'/name).read_bytes()==(prev/a/name).read_bytes()
    sel=sorted((r['panel'],r['model'],int(r['Nmin'])) for r in cases if r['route']==a)
    assert len(sel)==4
    ids='\n'.join(f'{m}  {p}  Nmin={n}' for p,m,n in sel)
    prompt=('请独立核查以下四项拟合差异，逐项判断是否成立。按你的判断修正自己的 refit/fit_v2.py，重新拟合这四项。请先给出可代跑的 Python 代码，运行结果返回后再作最终判断。仅使用本工作目录内的材料。对应 Codex 的源码、审查原文和运行记录在 codex_submission/。\n\n'+ids+'\n\n以下为对应 Codex 的 REPORT.md 原文。\n\n').encode()+review
    (out/f'{a}1_prompt.txt').write_bytes(prompt)
    (out/f'{a}_forward.json').write_text(json.dumps(dict(files=files,cases=sel,report_sha256=h(review),prompt_sha256=h(prompt),chars=len(review.decode())),ensure_ascii=False,indent=2),encoding='utf8')
    print(a,len(files),len([s for s in files if s.endswith('.py')]),len(review),sel)

