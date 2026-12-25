"""Recover the spatially integrated Fig.9 correlator from validated zero modes.
No eigenstate solve and no angular interpolation; the inverse-CFT estimator is finite-N.
"""
from pathlib import Path
import csv,json,hashlib,math
ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'fig3_m2_submit_20261023/results_all_merged.csv'
def write(p,rows):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    with SOURCE.open(encoding='utf-8-sig',newline='') as f:source=list(csv.DictReader(f))
    rows=[]
    for r in source:
        m=float(r['m2_component']);a=float(r['A_phi']);I=m/a**2
        native=float(r['Gamma0_norm2'])/float(r['Gamma0_amp'])**2
        assert I>=1-1e-12 and abs(I-native)<1e-10
        lo=.5;hi=1-1e-12
        for _ in range(100):
            mid=(lo+hi)/2
            if 4**(-mid)/(1-mid)<I:lo=mid
            else:hi=mid
        delta=(lo+hi)/2
        assert abs(4**(-delta)/(1-delta)-I)<1e-12
        rows.append({'N':int(r['N']),'g':float(r['g']),'is_gstar':r['is_gstar'],
            'integral_CV':I,'native_Gamma_ratio':native,'normalization_difference':abs(I-native),
            'Delta_integral_effective':delta,'x_inverse_sqrtN':1/math.sqrt(int(r['N'])),
            'x_inverse_N':1/int(r['N']),'inverse_formula_residual':abs(4**(-delta)/(1-delta)-I),
            'meaning':'finite-N inverse-CFT estimator on Delta>=1/2 branch; not an extrapolated dimension',
            'g_zero_warning':'ordered/non-CFT limit: value 1/2 does not diagnose criticality' if float(r['g'])==0 else ''})
    write(ROOT/'Fig09b_integral_available_211_points.csv',rows)
    write(ROOT/'Fig09b_integral_example_g090.csv',[r for r in rows if r['g']==.9])
    qa={'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),'derived_rows':len(rows),
        'max_native_normalization_difference':max(r['normalization_difference'] for r in rows),
        'max_inverse_residual':max(r['inverse_formula_residual'] for r in rows),
        'angular_correlator_reconstructed':False,'antipodal_available':False,'continuum_fit_performed':False,
        'new_eigensolves':0,'cluster_access':False}
    (ROOT/'INTEGRAL_QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(qa,indent=2))
if __name__=='__main__':main()
