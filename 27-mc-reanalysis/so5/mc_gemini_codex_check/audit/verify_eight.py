"""Re-evaluate all eight parameter vectors from Gemini using the frozen independent evaluator."""
from rescore import *
from new_check import names
from scipy.stats import chi2
import re

def readj(p):return json.loads(p.read_text(encoding='utf8'))
def get_trace(a):
    tasks=readj(HERE/f'{a}_trace.json')
    script=ROOT/a/'refit/fit_v3.py'
    answer=readj(ROOT/'receipts'/f'{a}1_reply.json')['result']['response']
    code=re.findall(r'\x60\x60\x60python\n([\s\S]+?)\x60\x60\x60',answer)
    assert len(code)==1 and code[0].strip()==script.read_text(encoding='utf8').strip()
    reply=readj(ROOT/'receipts'/f'{a}2_request.json')['p']['prompt']
    assert reply.endswith((ROOT/a/'run1.log').read_bytes().decode('utf8'))
    replay=(HERE/f'{a}_replay.log').read_text(encoding='utf8')
    assert replay.strip() in (ROOT/a/'run1.log').read_text(encoding='utf8')
    return tasks, replay.splitlines()

def compare():
    all_old=prior()
    changed=[r for r in records(HERE/'ordered_differences.csv') if abs(float(r['residual_delta']))>.1]
    assert len(changed)==8
    rows=[]
    vectors=[]
    for a in 'AB':
        olddata=data(a)
        oldR=correlation(a,olddata)[0]
        newdata=data(a,ROOT/a/'codex_submission/points.csv')
        newR=correlation(a,newdata)[0]
        codex={newkey(a,r):r for r in records(ROOT/a/'codex_submission/fits.csv')}
        trials,lines=get_trace(a)
        if a=='A':
            results=[json.loads(l) for l in lines if l.strip().startswith('{')]
            assert len(results)==4
            select={('Joint_CFP_FS',25):results[0],('Joint_CFP_noFS',25):results[1],
                    ('Joint_CFP_noFS',49):results[2],('ODE_CFP_FS(12p)',25):results[3]}
        else:
            select={l.split()[1].split('_Q_')[0]:json.loads(l.split(': ',1)[1]) for l in lines if l.startswith('AUDIT4 ')}
            assert len(select)==4
        for r in changed:
            if r['route']!=a:continue
            p,m,nmin=r['panel'],r['model'],int(r['Nmin'])
            key=(a,r['block'],p,nmin,m)
            c=codex[key]
            params=json.loads(c['params'])
            x_c=np.array([params[t] for t in names(key,params)])
            n,k=int(c['n']),int(c['k'])
            v2=all_old[key][2]
            assert abs(float(r['Gemini'])-v2)<1.e-7
            if a=='A':
                res=select[m,nmin]
                value=res['chi2']
                hits,valid,total=map(int,res['repeats'].split('/'))
                active=res['boundary']
                dop_diff=abs(res['chi2_DOP853']-value)
            else:
                res=select[p]
                value=res['c2_exact']
                hits=res['basins'][0]['hits']
                valid,total=map(int,res['n_valid_starts'].split('/'))
                active=res['active_bounds']
                dop_diff=abs(res['ode_c2_diff'])
            assert n-k==res['dof']
            match=[(i,s) for i,s in enumerate(trials) if s['status']>0 and len(s['x'])==len(x_c)
                and abs(s['cost2']-value)<.00000051]
            idx,sol=min(match,key=lambda pair:pair[1]['cost2'])
            x=np.array(sol['x'])
            if a=='A' and r['block']=='global':
                x=x[[5,6,7,11,8,9,10,0,1,2,3,4]]
            gg=score(key,x,olddata,oldR,k)
            cg=score(key,x_c,olddata,oldR,k)
            gc=score(key,x,newdata,newR,k)
            cc=score(key,x_c,newdata,newR,k)
            assert not any(s['guard'] for s in (gg,cg,gc,cc))
            assert abs(gg['chi2']-value)<5.1e-7 and abs(cc['chi2']-float(c['chi2']))<1.e-6
            assert abs(gg['chi2']-sol['cost2'])<1.e-7
            assert dop_diff<1.e-4
            better=gg['chi2']
            counterpart={'Joint_CFP_FS':'Joint_MC_FS','Joint_CFP_noFS':'Joint_MC_noFS',
                         'ODE_CFP_FS(12p)':'ODE_MC_FS(11p)','cfp_fs_10p':'boot_fs_any'}[m]
            other=(*key[:4],counterpart)
            rec,_,ref=all_old[other]
            if a=='B':
                # Verify Gemini's current fixed-candidate comparison locally from its stdout.
                loc=[json.loads(l.split(': ',1)[1]) for l in lines if l.startswith(f'LOC_W8 {p}_Q_') and 'N>=49:' in l]
                assert len(loc)==1
                cmp=loc[0]['boot_fs_any']['c2']
                assert abs(cmp-ref)<.0051
            rows.append(dict(route=a,model=m,panel=p,Nmin=nmin,n=n,k=k,dof=n-k,previous_Gemini=v2,
                 Codex=cc['chi2'],revised_Gemini=better,direct_delta=better-cc['chi2'],
                 Codex_on_Gemini=cg['chi2'],Gemini_on_Codex=gc['chi2'],
                 delta_on_Gemini=better-cg['chi2'],delta_on_Codex=gc['chi2']-cc['chi2'],
                 chi2_replay_abs_error=abs(better-sol['cost2']),p=chi2.sf(better,n-k),omega=gg['omega'],
                 hits=hits,n_valid=valid,n_attempted=total,active='|'.join(active),DOP853_diff_reported=dop_diff,
                 old_real_model=counterpart,old_real_chi2=ref,old_real_k=int(rec['k']),
                 delta_AIC_real_minus_slow=ref+2*int(rec['k'])-(better+2*k)))
            vectors.append(dict(key=key,trace_index_0based=idx,solver_status=sol['status'],score_order_x=x.tolist()))
    assert len(rows)==8
    rows.sort(key=lambda r:(r['route'],r['model'],r['panel'],r['Nmin']))
    save('eight.csv',rows)
    (HERE/'selected_vectors.json').write_text(json.dumps(vectors,indent=2)+'\n',encoding='utf8')
    for r in rows:
        print(r['route'],r['model'],r['panel'],r['Nmin'],*(format(r[k],'.8g') for k in
             ['revised_Gemini','p','delta_on_Gemini','delta_on_Codex','delta_AIC_real_minus_slow']),r['hits'],r['active'])
    for field in ['direct_delta','delta_on_Gemini','delta_on_Codex','chi2_replay_abs_error']:
        print(field,max(abs(r[field]) for r in rows))
if __name__=='__main__':compare()

