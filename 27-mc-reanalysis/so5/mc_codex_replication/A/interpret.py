"""Derived descriptions only. Does not refit or change selected models."""
from common import *
def describe():
    rows=list(csv.DictReader(open('fits.csv')))
    described=[]
    for row in rows:
        if row['model'] not in ['MC_FS','Joint_MC_FS']:continue
        v=json.loads(row['params'])
        p=4 if row['panel']=='all_S1' else labels.index(row['panel'])
        z,h=v['p0'],v['h']
        q2=v.get('d3',0.)
        f=-v.get('C3',-v.get('c0',0.))
        first=(1-2*q2*z)*(y*z+h*z*z)
        correction=-v['omega']*f
        roots=np.roots([v['p2'],v['p1'],z])
        described.append(dict(task=row['task'],panel=row['panel'],Nmin=row['Nmin'],
                        Qhat=1-r[p]-z+q2*z*z-f,z0=z,Qstar=1-r[p],beta_flow=first,beta_FS=correction,
                        beta_total=first+correction,P_root1=roots[0],P_root2=roots[1]))
    csvfile('endpoint_decomposition.csv',described)
    check=[]
    for p in range(5):
        for idx in (2,3):
            for j in range(16):
                a,b=idx,-1
                dt=t[b]-t[a]
                change=Q[p,b,j]-Q[p,a,j]
                se=np.hypot(sigma[p,b,j],sigma[p,a,j])
                check.append(dict(panel=labels[p],Nmin=N[idx],j=j+1,Q_endpoint=Q[p,b,j],Q_start=Q[p,a,j],
                                  Q_diff=change,se=se,beta_fd=-change/dt,se_beta=se/dt))
    csvfile('window_differences.csv',check)
if __name__=='__main__':
    describe()
