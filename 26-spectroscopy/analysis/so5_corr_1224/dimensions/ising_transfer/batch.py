"""Local table analysis only. First-level variants always exclude the four hard descendants."""
from transfer import *
from multi import FJ,FT
base=dict(first=True)
six=dict(first=True,six='L23')
slope=dict(**six,slopes=True)
cases={
    'scalar':dict(ops=(),curv=False,box=False),'two':dict(ops=(1,),curv=False,box=False),
    'four_levels':dict(ops=(1,3),curv=False,box=False),'plus_Tp':dict(curv=False,box=False),
    'curv_no_box':dict(box=False),'box_no_curv':dict(curv=False),'box':{},
    'box_g':dict(slopes=True),'box_C6':dict(six='L23'),'box_C6_g':dict(six='L23',slopes=True),
    'box_no_boot6':dict(six=7.23),'box_qmc':dict(gc0=G),'box_ope':dict(mode='constant'),
    'box_ope_g6':dict(mode='constant',six='L23',slopes=True),
    'box6_nocurv':dict(six='L23',curv=False),'box6_qmc':dict(six='L23',gc0=G),
    'box6_g_qmc':dict(six='L23',gc0=G,slopes=True),'box6_const':dict(six='L23',mode='constant'),
    'box6_const_qmc':dict(six='L23',mode='constant',gc0=G),'box_constExtra':dict(mode='extraConst'),
    'box6_alt':dict(six='L23',mode='alternate'),
    'box_alt':dict(mode='alternate'),'box_HF':dict(mode='atQMC'),
    'all_scalar':dict(first=True,ops=()),'all_sp':dict(first=True,ops=(1,)),
    'all_C4':dict(first=True,ops=(1,3)),'all_no_box':dict(first=True,box=False),
    'all_no_curve':dict(first=True,curv=False),'all':base,
    'six':six,'slopes':slope,'no_Tp':dict(**slope,ops=(1,3)),'no_sp':dict(**slope,ops=(3,2)),
    'all_g':dict(**base,slopes=True),'all_g_no_Tp':dict(**base,slopes=True,ops=(1,3)),
    'six_L19':dict(**base,six='L19'),'six_no_curve':dict(**six,curv=False),
    'no_boot6_g':dict(**base,six=7.23,slopes=True),'six_no_box':dict(**six,box=False),
    'six_ope_qmc':dict(**six,gc0=G,mode='constant'),
}
for key,args in [('all',base),('six',six),('slopes',slope)]:
    changes={'fixed_g_only':dict(fixedonly=True,box=False),'old_only':dict(w=(2,0)),
        'short':dict(hi=10),'n5':dict(lo=5),'n6':dict(lo=6),'n8':dict(lo=8),'n9':dict(lo=9),
        'mid':dict(w=(.8,1.1)),'wide':dict(w=(.7,1.5)),'Nminus1':dict(shift=1),
        'qmc':dict(gc0=G),'alt':dict(mode='alternate'),'const':dict(mode='constant'),
        'constExtra':dict(mode='extraConst'),'HF':dict(mode='atQMC'),'extrap':dict(mode='extrap'),
        'marginal':dict(freepower=0.),'unrestricted':dict(bound=4.)}
    for tag,c in changes.items():cases[key+'_'+tag]={**args,**c}
for h6 in [7.05,7.23,7.5,8.]:cases[f'proxy_{h6}']=dict(**base,six=h6)

def jt_check(sm,p):
    # Calibrate unknown amplitudes ONLY against primary gaps (no spin descendants).
    # Spin-0 O_s responses are measured at the tuned coordinates.
    a=p['alpha']
    jt=np.stack([2*a-2,a*OBS[:,3]-3],axis=1)
    z=(GG-.95)/.1
    x=(NN-sm['shift'])/(11-sm['shift'])
    q=sm['s']
    us=(sm.get('a',0)+sm['b']*(z if sm['fixgc'] is None else (GG-sm['fixgc'])/.1)+sm.get('c',0)/x)*x**((3-q)/2 if sm['freepower'] is None else sm['freepower'])
    js=us[:,None]*np.column_stack([FJ,FT])
    tr=p['tr']
    M=[];cs=[]
    for j,(name,l) in enumerate(zip(('sp','Tprime','C4','C6'),(0,2,4,6))):
        if name not in sm:continue
        h=p['hs'][j]
        u=x**((3-h)/2)*(sm[name]+sm.get(name+'_g',0)*z)
        M.append(u);cs.append(h*(h-3)+l*(l+1))
    B=np.stack(M,axis=1)
    amp,_,rank,sv=np.linalg.lstsq(B[tr],(jt-js)[tr],rcond=None)
    est=js+B@amp
    te=(js*(q*(q-3))+(B*np.array(cs))@amp)/np.array([12.,18.])
    gaps=a[:,None]*(1+OBS[:,7:11])-1
    true=np.column_stack([gaps[:,:2]@np.array([2,10])/12,gaps[:,2:]@np.array([4,14])/18])
    sm['jt_RMS']=rms((est-jt)[tr])
    sm['jt_cond']=sv[0]/sv[-1]
    sm['jt_max_abs_amp']=abs(amp).max()
    for j,tag in enumerate(('J','T')):
        sm['trace_'+tag]=rms((te-true)[TUNED&(NN>=7)&(NN<=11),j])
        sm['trace_'+tag+'_12']=(te-true)[-1,j]
    # Independent DMRG response of the scale-free observable 3 Ds/DT, near N=12 tuned point.
    i0,=np.flatnonzero((NN==12)&(GG==.9));i1=i0+1
    hf,=[r for r in read(SRC/'responses.csv') if r['N']=='12']
    t=3+est[:,1];s=p['pred'][:,0]
    u=(float(hf['g0'])-.9)/.1
    s0=s[i0]+u*(s[i1]-s[i0]);t0=t[i0]+u*(t[i1]-t[i0])
    sm['DMRG_derivative']=3*(float(hf['dS'])-float(hf['S'])/float(hf['stress'])*float(hf['dT']))/float(hf['stress'])
    sm['pred_derivative']=30*((s[i1]-s[i0])*t0-(t[i1]-t[i0])*s0)/t0**2
    return [dict(label=sm['label'],N=NN[i],g=GG[i],scale=a[i],deltaJ=jt[i,0],deltaT=jt[i,1],
            fit_J=est[i,0],fit_T=est[i,1],obs_Jtr=true[i,0],obs_Ttr=true[i,1],
            pred_Jtr=te[i,0],pred_Ttr=te[i,1]) for i in np.flatnonzero(TUNED)]

def main():
    save('levels',log)
    save('raw',[dict(N=NN[i],g=GG[i],tuned=TUNED[i],**dict(zip(names,Y[i]))) for i in range(len(Y))])
    fits=[];attempts=[];points=[];jt=[];pcheck=[]
    for label,args in cases.items():
        sm,at,p=solve(label,**args)
        attempts+=at
        if label in ('all','six','slopes','six_qmc','slopes_qmc','all_qmc','six_short','all_short','slopes_short','box','box_C6','all_no_curve','all_g'):
            jt+=jt_check(sm,p)
        pred=p['pred']
        obs=p['m']
        for i in np.flatnonzero(TUNED|p['tr']):
            a=p['alpha'][i]
            row=dict(label=label,N=NN[i],g=GG[i],tuned=TUNED[i],in_fit=p['tr'][i],g0=p['g0'][i],scale=a,
                    J=2*a,T=a*OBS[i,3],m_split2=pred[i,5]-pred[i,4],m_split3=pred[i,8]-pred[i,9],
                    data_split2=obs[i,5]-obs[i,4],data_split3=obs[i,8]-obs[i,9],
                    ratio_pred=(pred[i,8]-pred[i,9])/(pred[i,5]-pred[i,4]),
                    ratio_data=(obs[i,8]-obs[i,9])/(obs[i,5]-obs[i,4]))
            for j,name in enumerate(names):
                row[name+'_used']=p['fit'][i,j]
                row[name+'_pred']=pred[i,j];row[name+'_data']=obs[i,j];row[name+'_diff']=p['err'][i,j]
            points.append(row)
        sm['min_alpha']=np.min(p['alpha'][p['tr']]);sm['max_alpha']=np.max(p['alpha'][p['tr']])
        sm['max_primary_shift']=np.max(abs(pred[p['tr'],:3]-[sm['s'],sm['phi'],sm['t']]))
        sm['ratio12']=points[-1]['ratio_pred']
        fits.append(sm)
        print(label,round(sm['s'],4),round(sm['phi'],4),round(sm['t'],4),round(sm['gc'],4),round(sm['train'],5),round(sm['common_hold'],4),flush=True)
    for tag,r in [('fits',fits),('attempts',attempts),('points',points),('trace',jt)]:save(tag,r)
    (D/'sources.json').write_text(json.dumps(HASH,indent=2,ensure_ascii=False),encoding='utf8')
if __name__=='__main__':main()

