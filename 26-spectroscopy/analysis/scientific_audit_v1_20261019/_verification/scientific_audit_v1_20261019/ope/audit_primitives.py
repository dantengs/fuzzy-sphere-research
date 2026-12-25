"""Primitive full-Q/half checks and old clipped-source comparison.

This script does not call release OPE code or refit the entire channel catalogue.
"""
import collections
import csv
import hashlib
import json
import math
import re
import tomllib
from pathlib import Path
import numpy as np
from oracle import HERE, close, fixture_suite, spin_factor

ANALYSIS=HERE.parents[1]
RELEASE=ANALYSIS/'Nle10_stable_release_20261019'
OLD=ANALYSIS/'xy_ope_final_20261017'
FULL11=ANALYSIS/'xy_missing_submit_20261017/report_20261017_2141/fullQ/N11'
REP={0:'1',2:'5',3:'10',5:'14',6:'35',8:'35p',9:'30',10:'81',14:'55'}
DIM={'1':1,'5':5,'10':10,'14':14,'35':35,'35p':35,'30':30,'81':81,'55':55}
NAMES={('1',0,1,1):'identity',('1',0,1,2):'S',('1',0,1,3):'S_prime',
       ('1',0,-1,1):'S_minus',('5',0,-1,1):'phi',('5',0,-1,2):'phi_prime',
       ('14',0,1,1):'T',('14',0,1,2):'T_prime',('14',0,1,3):'T_double_prime',
       ('30',0,-1,1):'M6pi',('55',0,1,1):'M8pi',('10',1,1,1):'J',('1',2,1,1):'stress'}

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def output(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (HERE/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)

def rep(r,p):return REP.get(round(float(r[p+'_C2'])))

def rawkey(r):return (r['sector'],r['insertion'],int(r['rank']),r['X_label'],r['Z_label'])

def catalog(n):
    p=RELEASE/f'inputs/physics/N{n}/parity_kk.csv'
    rows=read(p); groups=collections.defaultdict(list);lookup={}
    for r in rows:
        if not close(float(r.get('threshold',.25)),.25):continue
        sector=f's{float(r["sA"]):g}_s{float(r["sB"]):g}'
        R=REP.get(round(float(r['C2'])));l=int(r['L']);P=int(r['P'])
        if R:groups[(sector,R,l,P)].append(r)
    for (sector,R,l,P),group in groups.items():
        for i,r in enumerate(sorted(group,key=lambda t:(float(t['Delta']),int(t['mode']))),1):
            label=f'kk_C2_{float(r["C2"]):g}_m{r["mode"]}'
            lookup[sector,l,label]={'name':NAMES.get((R,l,P,i),f'{R}|L{l}|P{P:+}|r{i}'),
              'P':P,'parity_ok':abs(float(r['P_expectation'])-P)<1e-6,
              'Delta':float(r['Delta']),'rep':R}
    return lookup

def normalized(r,o3,cg,even_S=True,odd_T_minus=True):
    l=int(r['rank']);a,b=float(r['me_1']),float(r['me_2'])
    route={'gamma2':'phi','tensorG':'T','singlet':'S'}[r['insertion']]
    x,z=rep(r,'X'),rep(r,'Z')
    ent=cg['factors'].get(f'{x}|'+{'phi':'5','T':'14','S':'1'}[route]+f'|{z}|{r["sector"]}',{})
    f=ent.get('factor')
    if ent.get('status')!='supported' or f is None or f<1e-12:return None
    diagonal=l==0 and r['X_label']==r['Z_label']
    if route=='phi':me=a;zn=o3['phi_normalization']
    elif route=='T':me=a+((-1)**l if odd_T_minus else 1)*b;zn=o3['Z_T']
    else:
        me=o3['beta'][0]*a+o3['beta'][1]*b
        if diagonal:me-=o3['vacuum_expectation_Os']
        zn=o3['gates']['Z_S_raw']
        if even_S and 'X_P' in r and 'Z_P' in r:me*=(1+int(r['X_P'])*int(r['Z_P']))/2
    signed=diagonal and route in ('T','S')
    v=spin_factor(l)*(me/(zn if route=='S' else abs(zn)) if signed else abs(me)/abs(zn))/f
    return {'route':route,'me':me,'z':zn,'cg':f,'lambda_iso':v,'lambda_3j':v*math.sqrt(DIM[z])}

def main():
    fixture_suite()
    cg=json.loads((RELEASE/'inputs/cg/cg_factors.json').read_text(encoding='utf-8'))
    geom=json.loads((HERE/'geometry_checks.json').read_text(encoding='utf-8'))
    independent_cg={r['key']:r['independent_factor'] for r in geom['SO5_lower']['CG_checks']}
    o3s={};raws={};cats={};cal=[];core=[];halfcore=[];PH=[];odd=[];metas=[]
    for n in range(5,11):
        o3=tomllib.loads((RELEASE/f'inputs/physics/N{n}/ope3.toml').read_text(encoding='utf-8'));o3s[n]=o3
        cat=catalog(n);cats[n]=cat
        rows=read(RELEASE/f'inputs/fullQ/N{n}/xy_blocks_raw.csv');raws[n]=rows
        for ns,path in [('integer',RELEASE/f'inputs/fullQ/N{n}/run_manifest.toml'),('half',RELEASE/f'inputs/half/N{n}/stageB_manifest.toml')]:
            if path.exists():
                m=tomllib.loads(path.read_text(encoding='utf-8'))
                metas.append({'N':n,'namespace':ns,**{k:m.get(k) for k in ['version','tcc_version','base_commit_expected','run','source_policy','source_capture_gate','full_Q_probe_gate','source_Delta_max']}})
        for i,r in enumerate(rows,2):
            l=int(r['rank']);sector=r['sector'];a=float(r['me_1']);b=float(r['me_2'])
            X=cat.get((sector,0,r['X_label']));Z=cat.get((sector,l,r['Z_label']))
            if not X or not Z:continue
            if max(abs(X['Delta']-float(r['X_Delta'])),abs(Z['Delta']-float(r['Z_Delta'])))>1e-7:continue
            val=normalized(r,o3,cg)
            # The normalization anchor is measured from the primitive rows.
            if sector=='s0_s0' and l==0:
                kind=None;expected=None;actual=None
                if X['name']=='identity' and Z['name']=='phi' and r['insertion']=='gamma2':
                    kind='phi_vacuum_anchor';actual=abs(a);expected=o3['phi_normalization']
                elif X['name']=='identity' and Z['name']=='T' and r['insertion']=='tensorG':
                    kind='T_vacuum_anchor';actual=abs(a+b);expected=o3['Z_T']
                elif X['name']=='identity' and Z['name']=='S' and r['insertion']=='singlet':
                    kind='S_vacuum_anchor_magnitude';actual=abs(o3['beta'][0]*a+o3['beta'][1]*b);expected=abs(o3['gates']['Z_S_raw'])
                elif X['name']=='identity' and Z['name']=='identity' and r['insertion']=='singlet':
                    kind='S_vacuum_expectation';actual=o3['beta'][0]*a+o3['beta'][1]*b;expected=o3['vacuum_expectation_Os']
                if kind:
                    cal.append({'N':n,'row':i,'kind':kind,'actual_primitive':actual,'release_parameter':expected,'abs_error':abs(actual-expected),'passed':close(actual,expected)})
            if r['insertion']=='singlet' and X['P']*Z['P']==-1 and X['parity_ok'] and Z['parity_ok']:
                me=o3['beta'][0]*a+o3['beta'][1]*b
                PH.append({'N':n,'sector':sector,'rank':l,'X':X['name'],'Z':Z['name'],'X_label':r['X_label'],'Z_label':r['Z_label'],
                           'me_density':a,'me_pair':b,'d_minus_8p':a-8*b,'raw_beta_me':me,'S_even_me':0.})
            if r['insertion']=='tensorG' and l%2 and X['parity_ok'] and Z['parity_ok']:
                odd.append({'N':n,'sector':sector,'rank':l,'X_rep':X['rep'],'Z_rep':Z['rep'],
                  'X_label':r['X_label'],'Z_label':r['Z_label'],'X_Delta':float(r['X_Delta']),'Z_Delta':float(r['Z_Delta']),
                  'X_sigmaE':float(r['X_sigmaE']),'Z_sigmaE':float(r['Z_sigmaE']),
                  'PH_allowed_for_even_T':X['P']*Z['P']==1,'plus':a+b,'minus':a-b,'Z_T':o3['Z_T'],
                  'cg':val['cg'] if val else None})
            # Named low-lying checks use only independently derived CG values.
            if not val or X['name'] not in ['identity','phi','T','S'] or Z['name'] not in ['identity','phi','T','S','J','stress']:continue
            if l%2 and r['insertion']=='tensorG':continue
            key=f'{X["rep"]}|'+{'phi':'5','T':'14','S':'1'}[val['route']]+f'|{Z["rep"]}|{sector}'
            if key not in independent_cg:continue
            f=independent_cg[key]
            iso=val['lambda_iso']*val['cg']/f
            inv3j=iso*math.sqrt(DIM[Z['rep']])
            reps=[X['rep'],{'phi':'5','T':'14','S':'1'}[val['route']],Z['rep']]
            K=cg['trace_K'].get('|'.join(reps))
            conv='trace' if K else '3j';coefficient=inv3j/K if K else inv3j
            if Z['name']=='J' and X['name']=='phi' and val['route']=='phi':conv='paper_current_HA';coefficient=inv3j/math.sqrt(20)
            if Z['name']=='stress' and X['name']=='phi' and val['route']=='phi':conv='canonical_I';coefficient=iso/math.sqrt(5)
            core.append({'N':n,'sector':sector,'rank':l,'X':X['name'],'insertion':val['route'],'Z':Z['name'],
              'row':i,'source_file':str(RELEASE/f'inputs/fullQ/N{n}/xy_blocks_raw.csv'),
              'me_1':a,'me_2':b,'connected_me':val['me'],'normalization':val['z'],'independent_cg':f,
              'spin_factor':spin_factor(l),'lambda_iso':iso,'lambda_3j':inv3j,
              'reported_convention':conv,'coefficient':coefficient,
              'PH_allowed':X['P']*({'phi':-1,'T':1,'S':1}[val['route']])*Z['P']==1})
        hcat=read(RELEASE/f'inputs/half/N{n}/projected_catalog.csv')
        hg=collections.defaultdict(list);hl={}
        for r in hcat:hg[(int(r['L']),round(float(r['C2'])),int(r['P']))].append(r)
        for (l,c,p),rs in hg.items():
            for j,r in enumerate(sorted(rs,key=lambda t:float(t['Delta'])),1):
                hl[l,r['label']]={'name':NAMES.get((REP.get(c),l,p,j),r['label']),**r}
        for i,r in enumerate(read(RELEASE/f'inputs/half/N{n}/xy_blocks_raw.csv'),2):
            l=int(r['rank']);X=hl.get((0,r['X_label']));Z=hl.get((l,r['Z_label']))
            if not X or not Z or X['name'] not in ['phi','T'] or Z['name'] not in ['phi','T','J']:continue
            val=normalized(r,o3,cg)
            if not val or r['insertion']=='tensorG' and l%2:continue
            key=f'{rep(r,"X")}|'+{'phi':'5','T':'14','S':'1'}[val['route']]+f'|{rep(r,"Z")}|half'
            if key not in independent_cg:continue
            iso=val['lambda_iso']*val['cg']/independent_cg[key]
            inv3j=iso*math.sqrt(DIM[rep(r,'Z')]);coef=None;conv='3j'
            if X['name']=='phi' and Z['name']=='J' and val['route']=='phi':coef=inv3j/math.sqrt(20);conv='paper_current_HA'
            elif X['name']==Z['name']=='phi' and val['route']=='S':coef=iso;conv='trace_signed_local_S'
            elif X['name']==Z['name']=='T' and val['route']=='S':coef=iso;conv='trace_signed_local_S'
            halfcore.append({'N':n,'namespace':'half_projected_local','row':i,'rank':l,'X':X['name'],'Z':Z['name'],
              'X_label':r['X_label'],'Z_label':r['Z_label'],'insertion':val['route'],'me_1':float(r['me_1']),
              'me_2':float(r['me_2']),'connected_me':val['me'],'normalization':val['z'],
              'independent_cg':independent_cg[key],'lambda_iso':iso,'lambda_3j':inv3j,
              'coefficient':coef,'convention':conv,
              'identity_limit':'local projected component; cross-sector continuum identity remains a hypothesis'})
    # Legacy comparisons retain both matrix parts and never invent missing rows.
    diffs=[];counts=[];new_scope_counts=[]
    for n in range(5,12):
        path=RELEASE/f'inputs/fullQ/N{n}/xy_blocks_raw.csv' if n<=10 else FULL11/'xy_blocks_raw.csv'
        new=raws[n] if n<=10 else read(path)
        old=read(OLD/f'inputs/N{n}/xy_blocks_raw.csv')
        oldint=[r for r in old if r['sector']!='half'];oldmap={rawkey(r):r for r in oldint}
        newmap={rawkey(r):r for r in new};common=set(oldmap)&set(newmap)
        counts.append({'N':n,'old_all_rows':len(old),'old_integer_rows':len(oldint),'fullQ_rows':len(new),
                       'common_integer_rows':len(common),'new_integer_rows':len(set(newmap)-set(oldmap)),
                       'removed_integer_rows':len(set(oldmap)-set(newmap))})
        oldsources={(r['sector'],r['X_label']) for r in oldint}
        added=collections.Counter((newmap[k]['sector'],newmap[k]['insertion'],
                    'source_existed_old' if (newmap[k]['sector'],newmap[k]['X_label']) in oldsources else 'new_source')
                    for k in set(newmap)-set(oldmap))
        for (s,ins,kind),count in sorted(added.items()):new_scope_counts.append({'N':n,'sector':s,'insertion':ins,'kind':kind,'count':count})
        for key in sorted(common):
            a,b=oldmap[key],newmap[key]
            d1=float(b['me_1'])-float(a['me_1']);d2=float(b['me_2'])-float(a['me_2'])
            cv_old=normalized(a,o3s[n],cg,even_S=False) if n<=10 else None
            cv_new=normalized(b,o3s[n],cg,even_S=False) if n<=10 else None
            row={'N':n,'sector':key[0],'insertion':key[1],'rank':key[2],'X_label':key[3],'Z_label':key[4],
              'X_C2':a['X_C2'],'Z_C2':a['Z_C2'],'X_Delta':float(a['X_Delta']),'Z_Delta':float(a['Z_Delta']),
              'X_sigmaE':float(a['X_sigmaE']),'Z_sigmaE':float(a['Z_sigmaE']),
              'old_me1':float(a['me_1']),'fullQ_me1':float(b['me_1']),'delta_me1':d1,
              'old_me2':float(a['me_2']),'fullQ_me2':float(b['me_2']),'delta_me2':d2,
              'parts_changed_at_audit_tolerance':not(close(float(a['me_1']),float(b['me_1'])) and close(float(a['me_2']),float(b['me_2']))),
              'source_support_count':b.get('source_support_count'),
              'source_discarded_weight_fullQ':b.get('source_discarded_weight')}
            if cv_old and cv_new:
                row.update(old_lambda3j_rawS=cv_old['lambda_3j'],fullQ_lambda3j_rawS=cv_new['lambda_3j'],
                    delta_lambda3j_rawS=cv_new['lambda_3j']-cv_old['lambda_3j'])
            diffs.append(row)
    # Rebuild odd-rank covariance from the *current fullQ* rows and exact pure
    # energies; do not trust a serialized N11 result as global validation.
    groups=collections.defaultdict(list)
    for r in odd:
        if max(r['X_sigmaE'],r['Z_sigmaE'])>1e-6 or r['cg'] is None:continue
        key=(r['N'],r['rank'],r['X_rep'],r['Z_rep'],round(r['X_Delta'],8),round(r['Z_Delta'],8))
        groups[key].append(r)
    cov=[]
    for k,rs in groups.items():
        if len({r['sector'] for r in rs})<2:continue
        plus=[abs(r['plus'])/r['cg'] for r in rs];minus=[abs(r['minus'])/r['cg'] for r in rs]
        if max(plus+minus)<1e-8:continue
        cov.append({'key':k,'n_sectors':len(rs),'sectors':[r['sector'] for r in rs],
          'plus_reduced':plus,'minus_reduced':minus,
          'plus_spread_relative':float(np.ptp(plus)/max(plus)) if max(plus) else 0.,
          'minus_spread_relative':float(np.ptp(minus)/max(minus)) if max(minus) else 0.})
    forbidden=[r for r in odd if not r['PH_allowed_for_even_T']]
    allowed=[r for r in odd if r['PH_allowed_for_even_T']]
    summary={'scope':'N5..10 core primitive and symmetry audit; N11 only legacy-source comparison',
      'calibration_checks':len(cal),'calibration_all_passed':all(r['passed'] for r in cal),
      'core_rows':len(core),'PH_forbidden_S_rows':len(PH),
      'PH_d_minus8p_max':max(abs(r['d_minus_8p']) for r in PH),
      'PH_rawS_max_abs':max(abs(r['raw_beta_me']) for r in PH),
      'odd_tensor_fullQ_rows':len(odd),'odd_tensor_forbidden_PH_rows':len(forbidden),
      'odd_tensor_forbidden_plus_max_over_Z':max(abs(r['plus']/r['Z_T']) for r in forbidden),
      'odd_tensor_forbidden_minus_max_over_Z':max(abs(r['minus']/r['Z_T']) for r in forbidden),
      'odd_tensor_allowed_plus_max_over_Z':max(abs(r['plus']/r['Z_T']) for r in allowed),
      'odd_tensor_allowed_minus_max_over_Z':max(abs(r['minus']/r['Z_T']) for r in allowed),
      'current_fullQ_covariance_groups':cov,
      'legacy_row_counts':counts,'legacy_common_rows_changed_parts':sum(r['parts_changed_at_audit_tolerance'] for r in diffs),
      'legacy_common_rawme_max_change':max(max(abs(r['delta_me1']),abs(r['delta_me2'])) for r in diffs),
      'legacy_pure_source_max_rawpart_change':max(max(abs(r['delta_me1']),abs(r['delta_me2'])) for r in diffs if r['X_sigmaE']<=1e-6),
      'legacy_changed_parts_pure_source_rows':sum(r['parts_changed_at_audit_tolerance'] for r in diffs if r['X_sigmaE']<=1e-6),
      'legacy_added_scope_counts':new_scope_counts,
      'source_metadata':metas}
    output('primitive_calibration.csv',cal);output('primitive_core.csv',core);output('PH_forbidden_S.csv',PH)
    output('odd_tensor_PH.csv',odd);output('legacy_source_comparison.csv',diffs)
    output('primitive_half_core.csv',halfcore)
    (HERE/'primitive_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in summary.items() if k not in ['current_fullQ_covariance_groups','source_metadata','legacy_row_counts']},ensure_ascii=False))
    print(json.dumps(counts))

if __name__=='__main__':main()
