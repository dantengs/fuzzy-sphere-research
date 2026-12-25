"""Independent matrix-level checks, separate from the coefficient merger."""
from pathlib import Path
import csv,json,math,hashlib

BASE=Path(__file__).resolve().parent
reports=[]
for n in range(5,12):
    path=BASE/'inputs'/f'N{n}'/'xy_blocks_raw.csv'
    if not path.exists():
        reports.append(dict(N=n,status='input_pending'));continue
    with path.open(newline='',encoding='utf-8-sig') as f: rows=list(csv.DictReader(f))
    matrices={}
    for row in rows:
        assert int(row['N'])==n
        for col in ('me_1','me_2','X_C2','Z_C2','X_Delta','Z_Delta','X_sigmaE','Z_sigmaE'):
            assert math.isfinite(float(row[col]))
        assert float(row['X_Delta'])<=5+1e-8
        assert float(row['Z_Delta'])<=6.6+1e-8
        key=(row['sector'],row['insertion'],int(row['rank']),row['X_label'],row['Z_label'])
        assert key not in matrices,key
        matrices[key]=row
    errors=[];pure_errors=[]
    for key,row in matrices.items():
        sector,ins,l,x,z=key
        if l:continue
        reverse=matrices.get((sector,ins,l,z,x))
        if reverse is None:continue
        for col in ('me_1','me_2'):
            a,b=float(row[col]),float(reverse[col])
            error=(abs(a-b),abs(a-b)/max(1,abs(a),abs(b)))
            errors.append(error)
            if max(float(row['X_sigmaE']),float(row['Z_sigmaE']))<1e-8:
                pure_errors.append(error)
    absolute=max((a for a,b in errors),default=0)
    scaled=max((b for a,b in errors),default=0)
    # The extractor truncates mixed scalar source coefficients to Delta<=5
    # with discarded weight<=1e-6, whereas targets keep the full Q column.
    # Exact conjugacy is required only for pure supported source states.
    pure_scaled=max((b for a,b in pure_errors),default=0)
    assert pure_scaled<1e-10,(n,pure_scaled)
    reports.append(dict(N=n,status='PASS',rows=len(rows),rank0_reverse_component_checks=len(errors),
                        max_Hermitian_absolute_error=absolute,max_Hermitian_scaled_error=scaled,
                        pure_reverse_component_checks=len(pure_errors),pure_max_scaled_error=pure_scaled,
                        mixed_state_policy='diagnostic_only_source_coefficient_tail_truncated_at_weight_1e-6',
                        sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
(BASE/'raw_matrix_verification.json').write_text(json.dumps(reports,indent=2)+'\n',encoding='utf-8')
print(json.dumps(reports,indent=2))
