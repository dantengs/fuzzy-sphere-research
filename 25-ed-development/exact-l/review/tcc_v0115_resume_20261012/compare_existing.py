import csv, json, pathlib, collections, tomllib
root=pathlib.Path(__file__).parent
base=pathlib.Path('n11_cpu_opt_20261010/receipts/final_3270')
def rows(p,delimiter=','):
    with open(p,encoding='utf-8',newline='') as f:return list(csv.DictReader(f,delimiter=delimiter))
old=rows(base/'audit/full_results-3270/original_states.csv')
new=rows(root/'evidence/results/final2_3333/n11/spectrum.tsv','\t')
unused=list(old); maxe=maxc=0.; matched=0
for x in new:
    candidates=[y for y in unused if int(y['sA'])==int(x['sA']) and int(y['sB'])==int(x['sB']) and int(y['L'])==int(x['L']) and abs(float(y['C2'])-float(x['C2']))<1e-5]
    y=min(candidates,key=lambda y:abs(float(y['energy'])-float(x['energy'])))
    de=abs(float(y['energy'])-float(x['energy']))
    if de>1e-7:raise ValueError('unmatched original spectrum')
    maxe=max(maxe,de);maxc=max(maxc,abs(float(y['C2'])-float(x['C2'])));matched+=1;unused.remove(y)
oldtw=rows(base/'results/full_N11-3270/ope/projected_towers.csv')
oldtw=sorted([x for x in oldtw if x['context']=='projected_t0.25' and int(x['C2'])==0 and int(x['L'])==0],key=lambda x:float(x['energy']))
newtw=rows(root/'evidence/results/hiscalar_3334/N11/ope/phi_phi_towers.csv')
newtw=sorted([x for x in newtw if x['basis']=='projected_t0.25' and int(x['C2'])==0],key=lambda x:float(x['energy']))
comp=[]
for x in oldtw:
    y=min(newtw,key=lambda y:abs(float(y['energy'])-float(x['energy'])))
    a=float(x['finite_N_magnitude']);b=float(y['finite_N_magnitude'])
    comp.append({'delta_3270':float(x['delta']),'delta_3335':float(y['delta_current_scaled']),
        'delta_difference':float(y['delta_current_scaled'])-float(x['delta']),
        'f_3270':a,'f_3335':b,'f_difference':b-a,
        'relative_f_change':(b-a)/a if abs(a)>1e-10 else None,
        'Hmix_raw_3270':float(x['Hmixres']),'Hmix_raw_3335':float(y['energy_mixing_residual'])})
rep={'J1_vs_3270_common_spectrum':{'matched':matched,'reference_states':len(old),
    'missing_states':len(unused),'max_energy_difference':maxe,'max_C2_difference':maxc,
    'unmatched_per_block':dict(collections.Counter(f"{x['pair']}_L{x['L']}" for x in unused))},
    'deep_3335_vs_3270':{'threshold':0.25,'reference_singlets_including_vacuum':len(oldtw),
    'deep_singlets_including_vacuum':len(newtw),'added_candidates':len(newtw)-len(oldtw),'common':comp,
    'additional_deltas':[float(x['delta_current_scaled']) for x in newtw[len(oldtw):]],
    'interpretation':'different source windows; finite-N low-K2 candidates; the zero-coupling state exists in both; S-prime/S-double-prime identity unconfirmed'}}
(root/'existing_results_comparison.json').write_text(json.dumps(rep,indent=2),encoding='utf-8')
print(json.dumps(rep,ensure_ascii=False,indent=2))
