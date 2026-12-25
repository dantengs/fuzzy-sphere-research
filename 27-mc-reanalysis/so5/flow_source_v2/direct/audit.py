"""Read-only recalculation of stored fits and CSV summaries, no new fitted model."""
import direct as d
import json,csv
import numpy as np
from pathlib import Path
from scipy.linalg import lstsq,solve_triangular
from scipy.stats import chi2

def load(f):return json.loads(Path(f).read_bytes())
def verify():
    for lock in ['CODE.lock.json','raw.lock.json']:
        files=load(lock)['files']
        assert d.fingerprint(files)==files
    R=load("fits.json");U=load("resamples.json")
    assert len(R)==100 and len(U)==27
    data=np.loadtxt('input.csv',delimiter=',',skiprows=1)
    N,t,Q,s=data.T
    # All displayed pairs in original angle order reconstructed without direct.Model.
    check=np.loadtxt('fig2b_check.csv',delimiter=',',skiprows=1)
    assert len(check)==96 and len({tuple(row[:3]) for row in check})==96
    yfull=1-Q
    # Same perturbations in sorted raw-data order
    draws=yfull+np.random.default_rng(267431).normal(size=(256,128))*s
    signedcounts={};fiterrors=[];drawerrors=[];nfits=0
    with open('models.csv','w',newline='') as fm,open('perturbations.csv','w',newline='') as fp:
        a=csv.writer(fm);b=csv.writer(fp)
        a.writerow('id success rows chi2 dof p omega omega_lo omega_hi touches best_at_edge intersection_lo intersection_hi n_valid_positive n_valid_negative opposite delta_all_negative delta_all_positive'.split())
        b.writerow('id total failure no_real no_valid multi_valid edge edge_lo edge_hi negative_one negative_one_interior positive_one positive_one_interior'.split())
        for key,r in R.items():
            assert r['success']
            env=r['profile']
            a.writerow([key,r['success'],r['rows'],r['chi2'],r['dof'],r['pval'],r['omega'] if key!='base' else None,
                    *(r['omegaRange'] if key!='base' else [None,None]),r['touch'],r['edge'],r['lo'],r['hi'],r['count_pos'],r['count_neg'],env['opposite'],
                    env.get('neg',{}).get('delta'),env.get('pos',{}).get('delta')])
            if '_' in key:
                minN,ar,p,v=key.split('_');minN=int(minN);alo,ahi=map(int,ar.split('-'));p,v=int(p),int(v)
            else:
                minN=25;alo=1;ahi=16;p=2;v=-1 if key=='base' else 1
            active=(check[:,0]>=minN)&np.isin(check[:,2],np.unique(t)[alo-1:ahi])
            i,j=zip(*[(np.flatnonzero((N==u)&(t==z))[0],np.flatnonzero((N==w)&(t==z))[0]) for u,w,z in check[active,:3]])
            ii,jj=map(np.array,(i,j))
            h=np.log(np.sqrt(N[jj]/N[ii]))
            L=(N[ii]*N[jj])**.25
            ref=np.prod(L)**(1/len(L))
            assert abs(r['Lref']-ref)<1e-11
            offset=r.get('offset',0.)
            def prep(q):
                z=((q[ii]+q[jj])/2-r['shift'])/r['scale']
                diff=(q[jj]-q[ii])/h-offset
                A=np.column_stack([z**k for k in range(p+1)])
                return z,diff,A
            z,diff,A=prep(yfull)
            def design(x,z,om):
                return np.column_stack([x]+[(ref/L)**om*z**k for k in range(v+1)])
            c=np.array(r['coeff'])
            gprime=np.polyval(np.polyder(c[:p+1][::-1]),z)
            aprime=np.polyval(np.polyder(c[p+1:][::-1]),z)
            slope=(gprime+aprime*(ref/L)**r['omega'])/r['scale']
            J=np.zeros((len(ii),len(s)))
            for zidx,(left,right) in enumerate(zip(ii,jj)):
                J[zidx,left]=(-1/h[zidx]-.5*slope[zidx])*s[left]
                J[zidx,right]=(1/h[zidx]-.5*slope[zidx])*s[right]
            if key=='double':J*=2
            V=J@J.T
            if key=='rho':
                V=.5*V+.5*J@(t[:,None]==t)@J.T
            C=np.linalg.cholesky(V)
            def solve(X,d):
                WX=solve_triangular(C,X,lower=True)
                wd=solve_triangular(C,d,lower=True)
                fit=lstsq(WX,wd,lapack_driver='gelsy')[0]
                return fit,np.linalg.norm(WX@fit-wd)**2
            allcost=np.array([solve(design(A,z,w),diff)[1] for w in r['grid']])
            nfits+=len(allcost)
            fiterrors.append(max(abs(allcost-np.asarray(r['loss']))/(1+allcost)))
            assert np.argmin(allcost)==r['i']
            assert abs(chi2.sf(min(allcost),r['dof'])-r['pval'])<1e-6
            if key in U:
                rows=U[key]
                assert len(rows)==256
                u=r['boot']
                b.writerow([key,u['total'],u['failure'],u['no_real'],u['no_valid'],u['multiple'],u['edge'],u['edge_lo'],u['edge_hi'],
                           u['neg']['one'],u['neg']['oneFree'],u['pos']['one'],u['pos']['oneFree']])
                for idx,item in enumerate(rows):
                    assert item['success']
                    xq,dq,Aq=prep(draws[idx])
                    fitted,cost=solve(design(Aq,xq,item['omega']),dq)
                    drawerrors.append(abs(cost-item['chi2'])/(1+cost))
                    roots=r['shift']+r['scale']*np.roots(np.array(item['coeff'][:p+1])[::-1])
                    inside=[zz.real for zz in roots if abs(zz.imag)<=1e-8 and r['lo']<zz.real<r['hi']]
                    slopes=[np.polyval(np.polyder(item['coeff'][:p+1][::-1]),(zz-r['shift'])/r['scale'])/r['scale'] for zz in inside]
                    assert item['count_pos']==sum(0<der<4/np.log(2) for der in slopes)
                    assert item['count_neg']==sum(-4/np.log(2)<der<0 for der in slopes)
    assert max(fiterrors)<1e-5 and max(drawerrors)<1e-5
    allmodels=[r for k,r in R.items() if '_' in k]
    groups={}
    for group,values in [('all',allmodels),('p_pass',[r for r in allmodels if r['pval']>=.01])]:
        groups[group]=dict(size=len(values),roots=sum(r['count']>0 for r in values),
          edge=sum(r['edge'] for r in values),touch=sum(r['touch'] for r in values),
          empty=sum(r['lo']>=r['hi'] for r in values),opposite=sum(r['profile']['opposite'] for r in values),
          all_negative_possible=sum(r['profile'].get('neg',{'delta':1e99})['delta']<=r['profile'].get('budget',0) for r in values))
    return dict(count=len(R),omega_nodes=nfits,center_max_abs_diff_cost_over_1pluscost=max(fiterrors),
        nPerturbationsChecked=len(drawerrors),sample_max_abs_diff_cost_over_1pluscost=max(drawerrors),groups=groups)

if __name__=='__main__':
    result=verify()
    d.write('audit.json',result)
    print(result)
