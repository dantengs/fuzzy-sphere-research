"""Recompute finite-N stress/current tuning from stored raw energies only.

Reads existing local snapshots; does not diagonalize, retune, or modify them.
The stress anchor is the lowest SO(5)-singlet L2 in s0_s0, while the current
anchor is the lowest C2=3 L1 in s0_s1. Internal T14 is reported separately.
"""
from pathlib import Path
import csv,json,tomllib,hashlib

ROOT=Path(__file__).resolve().parent
BASE=Path(r'E:/CodeXFiles/fuzzy sphere计算优化/analysis')

def read(path,delim=','):
    return list(csv.DictReader(path.open(encoding='utf-8-sig',newline=''),delimiter=delim))

def norm(row,kind):
    if kind=='N12':
        return dict(raw=row,sA=int(row['block'][1]),sB=int(row['block'][4]),
                    L=int(row['L']),C2=float(row['C2']),energy=float(row['energy']),
                    H_res=float(row['H_residual']),C2_res=float(row['C2_residual']),
                    index=int(row['original_index']),physical_parity=row['physical_parity'])
    return dict(raw=row,sA=int(row['sA']),sB=int(row['sB']),L=int(row['L']),
                C2=float(row['C2']),energy=float(row['energy']),H_res=float(row['H_res']),
                C2_res=float(row['C2_res']),index=int(row['index']) if 'index' in row else None,
                exchange_X=int(row['X']))

def lowest(rows,a,b,L,c):
    choices=[r for r in rows if (r['sA'],r['sB'],r['L'])==(a,b,L) and abs(r['C2']-c)<1e-5]
    if not choices:raise RuntimeError(f'Missing anchor {a,b,L,c}')
    return min(choices,key=lambda r:r['energy'])

records=[]
for n in range(5,13):
    if n<=10:
        folder=BASE/'Nle10_corrected_release_20261019/inputs/physics'/f'N{n}'
        config=folder/'coverage_run.toml';spec=folder/'spectrum.tsv'
        g=float(tomllib.loads(config.read_text(encoding='utf-8'))['run']['g'])
        rows=[norm(r,'integer') for r in read(spec,'\t')]
    elif n==11:
        folder=BASE/'xy_ope_final_20261017/inputs/N11'
        config=folder/'coverage_run.toml';spec=folder/'summary.tsv'
        g=float(tomllib.loads(config.read_text(encoding='utf-8'))['run']['g'])
        rows=[norm(r,'integer') for r in read(spec,'\t')]
    else:
        config=BASE/'n12_deeper_20261012/source/results/full_post/calibration.toml'
        spec=BASE/'so5_spectrum_N12_extrapolation_20261012/inputs/n12_tables/spectrum_all.csv'
        g=float(tomllib.loads(config.read_text(encoding='utf-8'))['g'])
        rows=[norm(r,'N12') for r in read(spec)]
    vac=lowest(rows,0,0,0,0);current=lowest(rows,0,1,1,3)
    stress=lowest(rows,0,0,2,0);tensor=lowest(rows,0,0,0,5)
    e0=vac['energy'];gj=current['energy']-e0;gt=stress['energy']-e0
    alpha=2/gj;D=2*gt/gj;F=D-3
    anchors={'vacuum':vac,'current':current,'stress':stress,'internal_T14':tensor}
    compact={k:{q:v for q,v in r.items() if q!='raw'} for k,r in anchors.items()}
    # Distinct singlet L2 candidates expose accidental use of the wrong state.
    l2=sorted([r for r in rows if (r['sA'],r['sB'],r['L'])==(0,0,2) and abs(r['C2'])<1e-5],key=lambda r:r['energy'])
    candidates=[dict(energy=r['energy'],Delta=alpha*(r['energy']-e0),C2=r['C2'],H_res=r['H_res']) for r in l2[:4]]
    assert abs(min(r['energy'] for r in rows)-e0)<1e-8
    records.append(dict(N=n,g=g,E0=e0,E_current=current['energy'],E_stress=stress['energy'],
                        current_gap=gj,stress_gap=gt,alpha_from_current=alpha,
                        Delta_stress=D,F=F,within_abs_F_1e_minus5=abs(F)<=1e-5,
                        Delta_internal_T14=alpha*(tensor['energy']-e0),
                        anchors=compact,singlet_L2_lowest_candidates=candidates,
                        next_singlet_L2_gap=float(l2[1]['energy']-l2[0]['energy']) if len(l2)>1 else None,
                        source_files=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in [config,spec]],
                        E0_is_lowest_over_stored_rows=True))

published=read(BASE/'Nle10_corrected_release_20261019/results/current/spectrum/calibration.csv')
for old in published:
    row=records[int(old['N'])-5]
    assert abs(row['F']-float(old['stress_minus_3']))<1e-12
    assert abs(row['alpha_from_current']-float(old['alpha_current']))<1e-12
report=dict(quantity='F(g)=2(E_stress-E0)/(E_J-E0)-3, with alpha fixed by J only',
            coupling='V/U',records=records,max_abs_F=max(abs(r['F']) for r in records),
            all_eight_within_abs_F_1e_minus5=all(r['within_abs_F_1e_minus5'] for r in records),
            passed='raw energy recomputation of finite-size matching at actual stored couplings',
            not_established=['global uniqueness of root over all couplings','absence of all spectral branch crossings','thermodynamic criticality','all irrelevant/relevant couplings tuned away'])
(ROOT/'tuning_raw_energy_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'rows':[{k:r[k] for k in ['N','g','Delta_stress','F','Delta_internal_T14','next_singlet_L2_gap']} for r in records],
                  'max_abs_F':report['max_abs_F'],'all_eight_pass':report['all_eight_within_abs_F_1e_minus5']},ensure_ascii=False,indent=2))
