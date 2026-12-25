"""Pair each new result by explicit experiment key. Run after both submissions are sealed."""
from rescore import *
from check_branch import branch
from scipy.stats import chi2
import re

def inputs():
    original={a:data(a) for a in 'AB'}
    new={a:data(a,ROOT/a/'points.csv') for a in 'AB'}
    out=[]
    for m,panel in enumerate(PANELS):
        for i,n in enumerate(SIZES):
            for j in range(16):
                row=dict(panel=panel,N=n,j=j+1)
                for h,tag in enumerate(('Q','sigma')):
                    for a in 'AB':
                        row['Codex'+a+'_'+tag]=new[a][h,m,i,j]
                        row['Gemini'+a+'_'+tag]=original[a][h,m,i,j]
                        row['delta_'+a+'_'+tag]=new[a][h,m,i,j]-original[a][h,m,i,j]
                    row['Codex_AB_'+tag]=new['A'][h,m,i,j]-new['B'][h,m,i,j]
                out.append(row)
    save('input_comparison.csv',out)
    for name in ('delta_A','delta_B','Codex_AB'):
        print('max input difference',name,*[max(abs(r[name+'_'+tag]) for r in out) for tag in ('Q','sigma')])
    comparisons=[]
    for a in 'AB':
        for i,n in enumerate(SIZES):
            for j in range(16):
                q1,s1=new[a][:,0,i,j]
                q2,s2=new[a][:,4,i,j]
                comparisons.append(dict(route=a,N=n,j=j+1,Q_fig2=q1,Q_s1=q2,sigma_fig2=s1,sigma_s1=s2,
                                        diff_Q=q1-q2,diff_sigma=s1-s2))
    save('between_figures.csv',comparisons)
    return original,new

def beta():
    old={}
    for line in (REF/'A/A_refit.txt').read_text(encoding='utf-8-sig').splitlines():
        if 'z_disc_odr_birge' not in line:continue
        p,n,d=re.fullmatch(r'\s*(\S+) N>=(\d+): (.*)',line).groups()
        old[p,n]=json.loads(d)
    new={(r['panel'],r['Nmin'],r['mode']):r for r in records(ROOT/'A/beta_stage2.csv')}
    results=[]
    for (p,n),o in old.items():
        raw,z,z7=[new[p,n,k] for k in ['raw','improved_6solves','improved_6updates']]
        results.append(dict(panel=p,Nmin=n,old_z_raw=o['z_disc_unscaled'],new_z_raw=raw['D_over_sd'],
                    old_z=o['z_disc_odr_birge'],new_z=z['D_over_sd'],new_z_after6updates=z7['D_over_sd'],
                    old_D=o['disc_odr'],new_D=z['D'],err=z['sd_D'],old_roots=o['roots_odr'],new_r1=z['r1'],
                    new_im1=z['im1'],new_r2=z['r2'],new_im2=z['im2'],umin=z['umin'],umax=z['umax'],
                    n_inside=z['n_in'],red_chi2=float(z['chi2'])/int(z['nu']),nominal_p=z['p']))
    assert len(results)==10
    save('beta_comparison.csv',results)
    print('beta rows',len(results),'largest |z diff| (prior rounded)',max(abs(float(x['new_z'])-x['old_z']) for x in results))

def compare():
    old,new=inputs()
    beta()
    R,info={},{}
    for a in 'AB':
        R[a],lam=correlation(a,new[a])
        info[a]=dict(shrink=lam,R=R[a].tolist(),eigs=np.linalg.eigvalsh(R[a]).tolist())
    (HERE/'correlation.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    gem=prior()
    newfits={}
    for a in 'AB':
        for r in records(ROOT/a/'fits.csv'):
            key=newkey(a,r)
            assert key not in newfits
            newfits[key]=r
    assert set(newfits)==set(gem),list(set(newfits)^set(gem))[:6]
    results=[]
    for key,(rec,x,ref) in gem.items():
        a,block,p,nmin,model=key
        n,k=int(rec['n']),int(rec['k'])
        r=newfits[key]
        assert n==int(r['n']) and k==int(r['k'])
        assert n==(8-SIZES.tolist().index(nmin))*int(rec['angles'])*(4 if p=='all_S1' else 1)
        v=float(r['chi2'])
        assert np.isfinite(v) and v>=0
        result=score(key,x,new[a],R[a],k)
        om=result['omega']
        replay=result['chi2']
        if result['guard']:
            assert key==('A','joint9','all_S1',25,'Joint_CFP_noFS')
            replay=branch(x,new[a],R[a])[1]['guarded_chi2']
        d=dict(route=a,block=block,panel=p,Nmin=nmin,model=model,n=n,k=k,dof=n-k,
               Gemini=ref,Codex=v,delta=v-ref,old_on_new=replay,input_shift=replay-ref,
               residual_delta=v-replay,old_guard=result['guard'],Gemini_omega=om,
               Codex_omega=r.get('omega',''),Gemini_red=ref/(n-k),Codex_red=v/(n-k),
               Gemini_p=chi2.sf(ref,n-k),Codex_p=chi2.sf(v,n-k),
               Gemini_AIC=ref+2*k,Codex_AIC=v+2*k)
        results.append(d)
    save('fit_comparison.csv',results)
    save('ordered_differences.csv',sorted(results,key=lambda r:-abs(r['residual_delta'])))
    summary=[]
    for a in ('A','B','both'):
        sub=[r for r in results if a=='both' or r['route']==a]
        for what in ('delta','residual_delta'):
            vals=np.array([r[what] for r in sub])
            summary.append(dict(route=a,measure=what,n=len(sub),
                  **{'within_'+str(e):int((abs(vals)<=e).sum()) for e in [.01,.1,1]},
                  med_abs=np.median(abs(vals)),largest_abs=abs(vals).max(),
                  lower_gt_0p1=int((vals<-.1).sum()),higher_gt_0p1=int((vals>.1).sum())))
    save('replication_counts.csv',summary)
    for row in summary:print(row)
    index={(r['route'],r['block'],r['panel'],r['Nmin'],r['model']):r for r in results}
    match={('A','local'):('MC_FS(8p)','CFP_FS(8p)'),
           ('A','global'):('ODE_MC_FS(11p)','ODE_CFP_FS(12p)'),
           ('A','joint9'):('Joint_MC_FS','Joint_CFP_FS'),
           ('B','local'):('boot_fs_any','cfp_fs_8p'),
           ('B','global'):('ode_fs_qrt_boot_any','ode_fs_qrt_cfp'),
           ('B','joint9'):('j_boot_fs_any','j_cfp_fs_strict'),
           ('B','joint6'):('j_boot_fs_any','j_cfp_fs_strict')}
    pairs=[]
    for (a,b),(m1,m2) in match.items():
        for p in (['all_S1'] if b.startswith('joint') else PANELS):
            for nmin in (25,49):
                real,slow=[index[a,b,p,nmin,m] for m in (m1,m2)]
                d=dict(route=a,block=b,panel=p,Nmin=nmin,n=real['n'],real=m1,slow=m2,
                       real_df=real['dof'],slow_df=slow['dof'],real_chi2=real['Codex'],slow_chi2=slow['Codex'],
                       real_red=real['Codex_red'],slow_red=slow['Codex_red'],real_p=real['Codex_p'],slow_p=slow['Codex_p'],
                       real_omega=real['Codex_omega'],slow_omega=slow['Codex_omega'],
                       delta_AIC=real['Codex_AIC']-slow['Codex_AIC'],prior_delta_AIC=real['Gemini_AIC']-slow['Gemini_AIC'])
                pairs.append(d)
    save('model_pairs.csv',pairs)
    assert len(pairs)==46
    print('rank direction changes',[(r['route'],r['block'],r['panel'],r['Nmin']) for r in pairs if r['delta_AIC']*r['prior_delta_AIC']<0])

if __name__=='__main__':
    compare()

