from pathlib import Path
from acceptance_primitives import read,ROOT
import json
rows=read(ROOT/'results/current/ope/per_N_rows.csv')
print(json.dumps([{k:r.get(k) for k in ['raw_row_id','X_rep','sector','cg_iso_signed','signed_invariant_certified','sign_convention']} for r in rows if r['raw_row_id']=='N10:integer_KK:row1606'],indent=2))
