"""Analysis variants are exploratory. No simulation or extrapolated observations."""
from gcfit import *
from itertools import product
M=dict(a=.6,b=1.4,order=3)
cases={}
for gr in ('ground','stat','all','spec'):
    for kind,p in [('free',None),('p1',1.)]:
        name=gr+'_'+kind
        args=dict(**M,group=gr,p=p)
        for suffix,kw in {'':{},'_out12':dict(hi=11),'_out11_12':dict(hi=10),'_holdg':dict(holdg=(.8,1.,1.2)),
            '_5':dict(lo=5),'_6':dict(lo=6),'_8':dict(lo=8),'_narrow':dict(a=.7,b=1.3),
            '_core':dict(a=.8,b=1.2),'_wide':dict(a=.5,b=1.5),'_grid':dict(a=.5,b=2.,lo=5),
            '_gridlog':dict(a=.5,b=2.,lo=5,coord='log'),'_shift':dict(shift=1),
            '_curve':dict(curv=True),'_quad':dict(order=2),'_irr2':dict(irr='quad'),
            '_double':dict(irr='double'),'_log':dict(coord='log'),'_R5':dict(norm='R5'),
            '_sd':dict(norm='sd'),'_loose':dict(cpt=False)}.items():
            cases[name+suffix]={**args,**kw}
    for ii,kw in enumerate([dict(coord='log'),dict(coord='rational'),dict(coord='reciprocal'),
         dict(irr='double'),dict(irr='double',coord='log')]):
        cases[gr+'_test'+str(ii)]=dict(group=gr,order=3,**kw)
for idx,kw in enumerate([dict(order=1,irr='const'),dict(order=1),{},dict(order=3),dict(cpt=False),dict(order=3,cpt=False),dict(curv=True),dict(irr='bare'),dict(irr='quad'),dict(p=None),dict(order=3,p=None),dict(order=3,irr='quad',p=None),dict(order=3,irr='two'),dict(group='noZ'),dict(group='noJ'),dict(group='noT'),dict(group='primary'),dict(group='spec'),dict(lo=5,b=1.5),dict(order=3,lo=5,b=1.5),dict(order=3,curv=True),dict(order=3,curv=True,p=None),dict(curv=True,irr='two'),dict(order=3,curv=True,irr='two'),dict(curv=True,irr='quad'),dict(order=3,curv=True,irr='quad'),dict(irr='two',cpt=False,order=3),dict(group='low',order=3),dict(group='basic',order=3),dict(group='ground',order=3,p=None),dict(order=3,curv=True,group='basic'),dict(order=3,curv=True,norm='sd'),dict(order=3,curv=True,cpt=False)]):
    cases['explore'+str(idx)]=kw
for key,kw in {'p090':dict(p=.9),'p110':dict(p=1.1),'p125':dict(p=1.25),'p150':dict(p=1.5),'p075':dict(p=.75),'n5grid':dict(lo=5,a=.5,b=2.),'unboxed':dict(domain=(.1,3.5)), 'reset':dict(domain=(.6,1.4)),
               'q025':dict(p=None,qfix=.25),'q040':dict(p=None,qfix=.4),'ground10':dict(norm='ground10'),'ground50':dict(norm='ground50')}.items():
    for gr in ['ground','stat','all','spec']:
        cases[gr+'_'+key]={**M,'group':gr,**kw}
for gr in ('ground','stat','all'):
    for kind,p in [('free',None),('p1',1.)]:
        for h in [11,12]:
            for z in ([.7,.8,.9,1.,1.1,1.2,1.3,1.4] if gr=='all' else np.arange(60,151,5)/100):
                name=f'profile_{gr}_{kind}_N{h}_{z:.2f}'
                cases[name]=dict(**M,group=gr,hi=h,p=p,gc=float(z))
def main():
    output=[];attempts=[];points=[];bad=[]
    for label,args in cases.items():
        try:sm,at,aux=fit(label,**args)
        except ValueError as err:
            bad.append(str(err))
            continue
        output.append(sm)
        attempts.extend(at)
        if not label.startswith('profile_') and label in ('stat_p1','stat_free','all_p1','all_free','ground_free','stat_p1_out12','stat_p1_holdg','stat_free_out12','stat_free_holdg','spec_p1','ground_free_out12','all_free_out12'):
            for i in np.where(aux['use']|aux['valid'])[0]:
                row=dict(label=label,N=N[i],g=g[i],train=aux['use'][i])
                for j,k in enumerate(aux['chan']):
                    row[NAMES[k]+'_obs']=Y[i,k];row[NAMES[k]+'_fit']=aux['pred'][i,j]
                points.append(row)
    print(len(output),len(attempts),len(bad))
    for file,records in [('fits',output),('attempts',attempts),('points',points),
                          ('profile',[r for r in output if r['label'].startswith('profile_')])]:save(file,records)
    (D/'failures.json').write_text(json.dumps(bad,indent=2),encoding='utf8')
    save('inputs',[dict(N=N[i],g=g[i],**dict(zip(NAMES,Y[i]))) for i in range(len(N))])
    if bad:print(bad[0][:550])
if __name__=='__main__':main()

