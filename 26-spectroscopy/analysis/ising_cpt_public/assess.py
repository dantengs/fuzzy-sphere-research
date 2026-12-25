from fit import *
from cpt import REF
def run():
    ff=ffks()
    hu=CB.copy();hu[:2]=[[1.0539,1.5441],[.0529,1.566]]
    variants={'CB':CB,'FFK3':ff[3],'FFK5':ff[5],'FFK9':ff[9],'Hu':hu}
    setups={'base':(),'box':('s20',),'boxP':('s20','s31'),'boxP3':('s20','s31','e33')}
    models=['A','B','C','D','E','E3','F','G','D6','E6','F6']
    stats=[];detail=[]; attempt=[];mix=[]
    starts=[(.65,1.25),(.55,1.65),(.9,1.8)]
    def add(name,model,lo=8,hi=32,setup='box',src='CB',nt=1,**opts):
        trials=[]
        for i,z in enumerate(starts[:nt]):
            rr=fit(model,lo,hi,fs=variants[src],extra=setups[setup],start=z,**opts)
            attempt.append(dict(name=name,start=i,**rr[0]))
            if rr[0]['status']>0: trials.append(rr)
        assert trials,name
        r,dt,mx=min(trials,key=lambda u:u[0]['train'])
        stats.append(dict(name=name,setup=setup,source=src,**r,ds=r['sigma']-REF[0],de=r['epsilon']-REF[1]))
        if name.startswith(('chain','anchor','test17','OPE','checkF','no_scan')) or name in ['win12','win16']:
            detail.extend(dict(name=name,**q) for q in dt)
            mix.extend(dict(name=name,**q) for q in mx)
        return r
    for model in models:
        add('chain_'+model,model,setup='base',nt=3)
        add('anchor_'+model,model,nt=3)
        for cut in (6,10,12,14,16):
            add('cut_'+model+'_'+str(cut),model,lo=cut)
    for setup in ['base','box','boxP','boxP3']:
        for model in ['C','D','E','E6','F6']:
            add('test17_'+model+'_'+setup,model,hi=17,setup=setup,nt=2)
            add('sensitivity_'+model+'_'+setup,model,setup=setup,nt=2)
    for src in variants:
        for model in ['E','E6']:
            for cut in [8,12,16]:
                add('OPE_'+src+'_'+model+'_'+str(cut),model,lo=cut,src=src,nt=2)
    for cut in [6,8,10,12,14,16,20]:
        add('win'+str(cut),'E6',lo=cut,nt=3)
        add('no_scan'+str(cut),'E6',lo=cut,fixed_h=True,nt=2)
    for hi in [16,17,20,24,28,32]:add('max'+str(hi),'E6',hi=hi,nt=2)
    for skip in [3.13,3.14,3.15]:add('skip'+str(skip),'E6',skip=skip)
    for model in ['E','E6']:
        add('shift_'+model,model,shift=1)
        add('field_'+model,model,dh=True,nt=2)
    write('attempts',attempt)
    write('fits',stats)
    write('predictions',detail)
    write('mixing',mix)
    # Energy units and data withheld from loss. Test by deliberately changing them.
    orig=fit('E6',extra=('s20',))[0]
    junk=obs.copy()
    junk[:,check]=junk[:,check]*3
    junk*=np.linspace(.6,2,len(N))[:,None]
    other=fit('E6',extra=('s20',),obs=junk)[0]
    np.testing.assert_allclose([orig[k] for k in ('sigma','epsilon','train')],[other[k] for k in ('sigma','epsilon','train')],atol=1e-8)
    assert all(x['level'] not in HOLD or not x['participated'] for x in detail)
    print(len(stats),len(attempt),'checked',sum(i['status']<=0 for i in attempt),'failed')
    for q in stats:
        if q['name'].startswith(('win','no_scan','anchor_','test17_E6_box','shift','field','max','skip')) or q['name'].startswith('OPE') and q['Nmin']==8 and q['model']=='E6':
            print(q['name'],*(round(float(q[k]),6) for k in ('sigma','epsilon','hc','train','hold','next_hold')))
    # Reference direct extrapolation with T=3. Never used in the fitted models.
    base=[]
    for lo in (6,8,10,12,14,16):
        g=[r for r in rows('spectrum') if r['N']>=lo]
        for p in [1,.414755]:
            b=np.polyfit([1/r['N']**p for r in g],[[3*r[k]/r['T'] for k in ('s','e')]for r in g],1)[1]
            base.append(dict(Nmin=lo,p=p,sigma=b[0],epsilon=b[1]))
    write('baseline',base)
if __name__=='__main__':run()

