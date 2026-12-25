import ast,json,pathlib
import pandas as pd,numpy as np
root=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.4.0_hardening_20261025')
base=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090')
source=(root/'blindpd/harden.py').read_text(encoding='utf8');tree=ast.parse(source)
# Execute the production AST statements for baseline-primary alignment and regression, on immutable saved CSVs.
align=next(n for n in ast.walk(tree) if isinstance(n,ast.Assign) and n.lineno==177)
gate=next(n for n in ast.walk(tree) if isinstance(n,ast.Assign) and n.lineno==178)
N=12
raw0=pd.read_csv(base/'raw_levels_all_copies.csv');prim0=pd.read_csv(base/'primary_modes_all_copies.csv')
rw=raw0[raw0.N==N].reset_index(drop=True).copy();b=rw.copy();pr=prim0[prim0.N==N].copy()
removed=pr.sort_values('Delta').iloc[-1]
pr=pr[pr.pid!=removed.pid].copy()
hc=json.loads((root/'config/harden_v1.json').read_text(encoding='utf8'))
exec(compile(ast.fix_missing_locations(ast.Module(body=[align,gate],type_ignores=[])),'production_regression_fragment','exec'))
result=dict(original_primary_rows=int((prim0.N==N).sum()),recomputed_primary_rows=len(pr),aligned_baseline_rows=len(bp),removed_pid=int(removed.pid),removed_Delta=float(removed.Delta),regression_passed=bool(ok))
print(json.dumps(result,indent=2));assert ok
pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_review_20261025_codex\harden\regression_missing_mode.json').write_text(json.dumps(result,indent=2),encoding='utf8')
