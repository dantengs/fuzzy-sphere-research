"""Independent corrected-output acceptance. Uses source tables, never producer functions."""
import argparse,collections,json,math,tomllib
from pathlib import Path
import numpy as np
from acceptance_primitives import ROOT,HERE,read,near,fixture_suite,account,assert_sizes,linear

def finite(x):
    try:return math.isfinite(float(x))
    except (TypeError,ValueError):return False

def true(x):return str(x).lower() in ('true','1','1.0')

def ls(ns,ys,power=1,quad=False):
    x=np.array(ns,dtype=float)**(-power);X=np.column_stack([np.ones(len(x)),x]+([x*x] if quad else []))
    return float(np.linalg.lstsq(X,np.asarray(ys),rcond=None)[0][0])

def run(out):
    fixture_suite()
    out=Path(out);errors=[];counts=collections.Counter()
    def check(label,fn):
        try:fn();counts[label.split(':')[0]]+=1
        except Exception as e:errors.append(dict(check=label,error=str(e)))
    def req(b,message='failed'):
        if not b:raise AssertionError(message)
    hist=read(ROOT/'audit_inputs/ope/legacy_620_affected_channels.csv');cl=read(out/'historical_97/channel_reprocessing.csv')
    check('97_accounting',lambda:account([r['channel_key'] for r in hist],cl))
    outside=[r for r in cl if 'outside_N_le_10' in r['status']]
    check('one_N11_only',lambda:req(len(outside)==1 and outside[0]['excluded_historical_Ns']=='11'))
    for r in outside:
        check('outside_no_fabrication',lambda r=r:req(not r['fit_Ns'] and not r['scope_Ns'] and all(not finite(r[k]) for k in ['lambda_3j_inf','SE','err_main','model_diff']+[f'lambda_3j_N{n}' for n in range(5,11)])))
    rows=read(out/'ope/per_N_rows.csv');routes=read(out/'ope/routes.csv');rlookup={(r['namespace'],r['channel_key'],r['directed_route_key']):r for r in routes}
    configs={n:tomllib.loads((ROOT/f'inputs/physics/N{n}/ope3.toml').read_text(encoding='utf-8-sig')) for n in range(5,11)}
    dims={'1':1,'5':5,'10':10,'14':14,'35':35,'35p':35,'35prime':35,'30':30,'55':55,'81':81}
    signedcg={('5','s0_s0'):math.sqrt(5/14)*4/math.sqrt(20),('5','half'):-math.sqrt(5/14)/math.sqrt(20),('14','s0_s0'):1/math.sqrt(3),('14','half'):1/(2*math.sqrt(3)),('14','s1_s1'):-1/math.sqrt(27)}
    from harmonic_cg_oracle import factors,fixtures
    fixtures()
    for rep,k in [('30',3),('55',4)]:
        fs=factors(k)
        for sector,l in [('s0_s0',0),('half',1),('s1_s1',2),('s2_s2',4)]:
            if l<=k:signedcg[(rep,sector)]=fs[l]
    from weyl_cg_oracle import weyl35_factor
    signedcg[('35p','s1_s1')]=weyl35_factor()
    for r in rows:
        n=int(r['N']);check('input_N_scope:'+r['raw_row_id'],lambda n=n:req(5<=n<=10))
        if r['namespace']=='integer_KK':check('fullQ_input:'+r['raw_row_id'],lambda r=r:req(float(r['source_discarded_weight'])==0 and r['source_profile']=='full_saved_KK_Q_sources_no_tail_drop_v1'))
        for side in ['X','Z']:
            if r.get(side+'_name') in ('S_prime','S_minus'):
                expected=1 if r[side+'_name']=='S_prime' else -1
                check('name_parity:'+r['raw_row_id']+side,lambda r=r,side=side,expected=expected:req(int(r[side+'_P_exact'])==expected and float(r[side+'_C2'])==0))
        if r['normalization_status']!='ok':continue
        l=int(r['rank']);op=r['route'];cfg=configs[n];a=float(r['me_1']);b=float(r['me_2']);c=float(r['cg_iso'])
        diagonal=l==0 and r['X_label']==r['Z_label'];spin=math.sqrt(math.prod(range(1,2*l+2,2))/math.factorial(l))
        if op=='T' and diagonal and (r['X_rep'],r['sector']) in signedcg:
            expectedcg=signedcg[(r['X_rep'],r['sector'])]
            check('independent_signed_CG:'+r['raw_row_id'],lambda r=r,expectedcg=expectedcg:near(float(r['cg_iso_signed']),expectedcg))
            value=spin*(a+b)/abs(float(cfg['Z_T']))/expectedcg*math.sqrt(dims[r['Z_rep']])
            check('independent_signed_reduction:'+r['raw_row_id'],lambda r=r,value=value:near(float(r['lambda_3j']),value))
        if op=='T' and diagonal and (r['X_rep'],r['sector']) not in signedcg:
            check('unsupported_sign_blocked:'+r['raw_row_id'],lambda r=r:req(not true(r['signed_invariant_certified']) and r['sign_convention']=='magnitude_phase_not_fixed' and not finite(r['physical_lambda_3j'])))
        if op=='T' and l%2:
            check('oddT_physical_blank:'+r['raw_row_id'],lambda r=r:req(not true(r['physical_publication_allowed']) and not finite(r['physical_lambda_3j'])))
            for sign,field in [(1,'lambda_3j_tensor_plus_diagnostic'),(-1,'lambda_3j_tensor_minus_diagnostic')]:
                value=spin*abs(a+sign*b)/abs(float(cfg['Z_T']))/c*math.sqrt(dims[r['Z_rep']])
                check('oddT_independent_diagnostic:'+r['raw_row_id']+field,lambda r=r,field=field,value=value:near(float(r[field]),value))
        if r['raw_row_id']=='N5:integer_KK:row737':
            value=spin*abs(a)/abs(float(cfg['phi_normalization']))/c*math.sqrt(dims[r['Z_rep']])
            check('blocked_Bose_diagnostic_oracle',lambda r=r,value=value:(req(r['status']=='symmetry_gate_failed' and not finite(r['lambda_3j']) and not finite(r['physical_lambda_3j']) and not true(r['physical_publication_allowed'])),near(float(r['lambda_3j_diagnostic']),value)))
    for r in routes+cl:
        ident=r.get('channel_key','')+'|'+r.get('route','legacy')
        for key in ('fit_Ns','quadratic_Ns','sqrt_Ns','all_sizes_quadratic_Ns','all_sizes_sqrt_Ns'):
            check('fit_scope:'+ident+key,lambda r=r,key=key:assert_sizes(r[key]))
        nn=list(assert_sizes(r['fit_Ns']));vals={n:float(r[f'lambda_3j_N{n}']) for n in range(5,11) if finite(r[f'lambda_3j_N{n}'])}
        if finite(r['lambda_3j_inf']):
            check('main_N_binding:'+ident,lambda nn=nn,vals=vals:req(nn==[n for n in range(6,11) if n in vals] and len(nn)>=4))
            a,se=linear(nn,[vals[n] for n in nn]);check('independent_main:'+ident,lambda r=r,a=a:near(float(r['lambda_3j_inf']),a))
            check('independent_SE:'+ident,lambda r=r,se=se:near(float(r['SE']),se))
            shifts=[]
            for w in ([5,6,7,8,9],[7,8,9,10]):
                wn=[n for n in w if n in vals]
                if len(wn)>=4:shifts.append(abs(linear(wn,[vals[n] for n in wn])[0]-a))
            if shifts:check('independent_error:'+ident,lambda r=r,a=a,se=se,shifts=shifts:near(float(r['err_main']),math.hypot(se,max(shifts))))
            else:check('missing_error_blank:'+ident,lambda r=r:req(not finite(r['err_main'])))
            for col,power,quad in [('quadratic_intercept',1,True),('sqrt_intercept',.5,False)]:
                value=ls(nn,[vals[n] for n in nn],power,quad)
                check('independent_model:'+ident+col,lambda r=r,col=col,value=value:near(float(r[col]),value))
            check('sameNs_models:'+ident,lambda r=r:req(r['fit_Ns']==r['quadratic_Ns']==r['sqrt_Ns']))
    for r in routes:
        ident=r['directed_route_key']
        for conv,scale in [('iso',1/math.sqrt(dims[r['C_rep']])),('trace',1/float(r['trace_K']) if finite(r['trace_K']) else None)]:
            if scale is None:continue
            for field in ['SE','sys_window','err_main','quadratic_model_shift','sqrt_model_shift','model_diff','route_diff']:
                if finite(r[field]):check('units:'+ident+conv+field,lambda r=r,conv=conv,field=field,scale=scale:near(float(r[f'lambda_{conv}_{field}']),float(r[field])*scale))
        if r['route']=='T' and int(r['spin'])%2:check('oddT_route_physical_blank:'+ident,lambda r=r:req(all(not finite(r[f'physical_lambda_{c}_inf']) for c in ['3j','iso','trace'])))
        if r['sign_convention']=='magnitude_phase_not_fixed' and finite(r['lambda_3j_inf']) and float(r['lambda_3j_inf'])<0:check('negative_magnitude_blocked:'+ident,lambda r=r:req(not finite(r['physical_lambda_3j_inf'])))
    comps=read(out/'ope/route_comparisons.csv')
    for r in comps:
        a=rlookup[(r['namespace'],r['channel_key'],r['route_A'])];b=rlookup[(r['namespace'],r['channel_key'],r['route_B'])]
        common=[n for n in range(6,11) if finite(a[f'lambda_3j_N{n}']) and finite(b[f'lambda_3j_N{n}'])]
        check('route_commonNs',lambda r=r,common=common:req(r['common_Ns']==';'.join(map(str,common))))
        if len(common)<4:continue
        signed=a['sign_convention']==b['sign_convention']=='signed_invariant_certified'
        check('route_sign_policy',lambda r=r,signed=signed:req(r['comparison_basis']==('signed_common_invariant_phase' if signed else 'finite_N_magnitudes_before_common_window_fit')))
        mag=not signed;av=[float(a[f'lambda_3j_N{n}']) for n in common];bv=[float(b[f'lambda_3j_N{n}']) for n in common]
        if mag:av=list(map(abs,av));bv=list(map(abs,bv))
        ai=linear(common,av)[0];bi=linear(common,bv)[0]
        check('route_intercepts',lambda r=r,ai=ai,bi=bi:(near(float(r['intercept_A']),ai),near(float(r['intercept_B']),bi)))
        if finite(r['route_diff']):check('route_difference',lambda r=r,ai=ai,bi=bi:near(float(r['route_diff']),abs(ai-bi)))
    from route_aggregation_tests import fixtures as aggregation_fixtures
    aggregation_fixtures()
    for r in routes:
        associated=[];reversediffs=[];crosspairs=0
        for p in comps:
            if p['namespace']!=r['namespace'] or p['channel_key']!=r['channel_key'] or r['directed_route_key'] not in (p['route_A'],p['route_B']):continue
            a=rlookup[(p['namespace'],p['channel_key'],p['route_A'])];b=rlookup[(p['namespace'],p['channel_key'],p['route_B'])]
            distinct=a['route']!=b['route']
            check('pair_type',lambda p=p,distinct=distinct:req(p['comparison_type']==('different_insertions' if distinct else 'same_insertion_reverse_consistency')))
            if distinct:crosspairs+=1
            if finite(p['route_diff']):(associated if distinct else reversediffs).append(float(p['route_diff']))
        if associated:check('independent_insertion_aggregation:'+r['directed_route_key'],lambda r=r,associated=associated:near(float(r['route_diff']),max(associated)))
        else:check('no_independent_insertion_blank:'+r['directed_route_key'],lambda r=r,crosspairs=crosspairs:req(not finite(r['route_diff']) and r['route_diff_status']==('different_insertions_insufficient_common_sizes' if crosspairs else 'no_different_insertions_comparison')))
        if reversediffs:check('reverse_consistency_aggregation:'+r['directed_route_key'],lambda r=r,reversediffs=reversediffs:near(float(r['reverse_consistency_diff']),max(reversediffs)))
        else:check('no_reverse_consistency_blank:'+r['directed_route_key'],lambda r=r:req(not finite(r['reverse_consistency_diff'])))
        for conv,scale in [('3j',1),('iso',1/math.sqrt(dims[r['C_rep']])),('trace',1/float(r['trace_K']) if finite(r['trace_K']) else None)]:
            if scale is not None and finite(r['reverse_consistency_diff']):check('reverse_consistency_units:'+conv,lambda r=r,conv=conv,scale=scale:near(float(r[f'lambda_{conv}_reverse_consistency_diff']),float(r['reverse_consistency_diff'])*scale))
    oldpairs=json.loads((HERE/'cross_insertion_before_clarification.json').read_text(encoding='utf8'))
    pairkey=lambda p:(p['namespace'],p['channel_key'],p['route_A'],p['route_B'])
    newpairs={pairkey(p):p for p in comps if p['comparison_type']=='different_insertions'}
    check('cross_insertion_pair_set_unchanged',lambda:req(set(map(pairkey,oldpairs))==set(newpairs)))
    for p in oldpairs:
        new=newpairs[pairkey(p)]
        for field in ['common_Ns','intercept_A','intercept_B','route_diff','lambda_iso_route_diff','lambda_trace_route_diff']:
            if finite(p[field]):check('cross_insertion_numeric_unchanged:'+field,lambda p=p,new=new,field=field:near(float(p[field]),float(new[field])))
            else:check('cross_insertion_metadata_unchanged:'+field,lambda p=p,new=new,field=field:req(p[field]==new[field]))
    cat=read(out/'spectrum/catalog.csv');amb=[r for r in cat if r['track_id']=='C2=20|L=0|P=-1|r=001']
    check('paper91_not_new',lambda:req(len(amb)==1 and true(amb[0]['generic_paper_exists']) and not true(amb[0]['paper_transfer_authorized']) and amb[0]['PD_label']=='unknown'))
    report=dict(output=str(out),counts=dict(counts),total_checks=sum(counts.values())+len(errors),failures=len(errors),errors=errors,scope='independent output arithmetic, explicit low-CG geometry, scope and publication gates; no CFT certification')
    (HERE/('acceptance_'+out.name+'.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps({k:v for k,v in report.items() if k!='errors'},indent=2));print(json.dumps(errors[:12],ensure_ascii=False,indent=2))
    if errors:raise SystemExit(1)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('output',type=Path);run(p.parse_args().output)





