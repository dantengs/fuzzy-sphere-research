"""Step design in the conventions of the original article. No simulated data."""
from forecast import *
u=1-M.QS[0]
def estimate():
    rows=[]
    for n,m in [(49,97),(97,193),(137,273),(193,385),(273,545),(385,769),(49,193),(97,385),(193,769)]:
        b=(m/n)**.5
        a=b**M.Y
        for distance in [.005,.010,.015,.020]:
            D=(a-1)*distance
            rows.append(dict(n=n,m=m,b=b,rho=a,offset=distance,u_target=u+distance,D_linear=D,
                             sigma_for_3=D/(3*np.hypot(1,a)),sigma_for_5=D/(5*np.hypot(1,a)),
                             sigma_for_fixed_beta001_3=.01*np.log(b)/(3*np.sqrt(2)),
                             correction_ratio_w1=1/b,correction_ratio_w13=1/b**1.3))
    fileout('step_precision.csv',rows)
    print('u*',u,'y',M.Y)
    for z in rows:
        if z['offset']==.01 and z['n']==193:print(z)
    print('n, L, work factor')
    for n in (97,137,193,273,385,545,769):
        print(n,np.sqrt(n),(n/193.)**3.5)
    print('measured target vicinity')
    for i in [-3,-2,-1]:
        for j in [13,14,15,16]:
            print(M.N[i],j,1-Q[i,j-1,0], E[i,j-1,0])
    paths=list(csv.DictReader((root/'conditional_predictions.csv').open()))
    out=[]
    for g in range(len(groups)):
        for left,right in [(97,193),(137,273),(193,385),(273,545),(385,769)]:
            for branch in ('real','slow'):
                def at(n):
                    return [(int(p['j']),1-float(p['Q_'+branch])) for p in paths if int(p['N'])==n and
                            int(p['group'])==g and p['panel'] in ('fig2_a','figs1_r3')]
                ls,rs=map(at,[left,right])
                for dist in (-.01,0,.01,.02):
                    ut=u+dist
                    # Diagnostic interpolation between consecutive measured angles, no extrapolation.
                    hits=[]
                    for i in range(len(ls)-1):
                        j,a=ls[i]
                        k,b=ls[i+1]
                        if (a-ut)*(b-ut)<=0 and a!=b:
                            f=(ut-a)/(b-a)
                            hits.append(((1-f)*M.TH[j-1]/np.pi+f*M.TH[k-1]/np.pi,(1-f)*rs[i][1]+f*rs[i+1][1]-ut))
                    out.append(dict(group=g,n=left,m=right,branch=branch,offset=dist,brackets=len(hits),
                              theta_pi=hits[0][0] if len(hits)==1 else None,D=hits[0][1] if len(hits)==1 else None,
                              u_max=max(p[1] for p in ls)))
    fileout('step_predictions.csv',out)
if __name__=='__main__':estimate()

