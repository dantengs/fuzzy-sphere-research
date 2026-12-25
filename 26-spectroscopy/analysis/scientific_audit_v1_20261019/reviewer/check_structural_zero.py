import csv,json
from pathlib import Path
O=Path(__file__).parent
R=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\Nle10_stable_release_20261019\results\kk_update_20261019')
rows=list(csv.DictReader((R/'spectrum/raw_state_catalog.csv').open(encoding='utf-8-sig')))
out=[]
for n in range(5,11):
    sub=[r for r in rows if r['N']==str(n) and r['C2']=='8']
    e0=min(float(r['Delta']) for r in sub if r['L']=='0');e1=min(float(r['Delta']) for r in sub if r['L']=='1')
    assert e1>e0
    # A completely arbitrary nonzero matrix also vanishes under this mask.
    arbitrary_unmasked_overlap=3.0
    masked_overlap=arbitrary_unmasked_overlap*int(e1<e0-1e-10)
    assert masked_overlap==0 and arbitrary_unmasked_overlap!=0
    out.append(dict(N=n,scalar_Delta=e0,minimum_saved_C2_8_L1_Delta=e1,gap=e1-e0,arbitrary_overlap=arbitrary_unmasked_overlap,masked_overlap=masked_overlap,interpretation='structural_zero_under_lowering_mask_not_disproof_of_candidate'))
with (O/'35prime_structural_zero.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print(json.dumps(out,indent=2))
