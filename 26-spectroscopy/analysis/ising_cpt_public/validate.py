from fit import *
import csv,platform,scipy,PyPDF2,matplotlib
from pathlib import Path
def additional():
    bench=ffks()
    second=[]; compare=[]; report=[]
    for model in ['E','E6']:
        for v,src in [('CB',CB),('FFK3',bench[3])]:
            for lo,hi in [(8,32),(12,32),(16,32),(8,17)]:
                for secondorder in [False,True]:
                    r,dt,ms=fit(model,lo=lo,hi=hi,extra=('s20',),fs=src,second=secondorder)
                    second.append(dict(ope=v,**r))
    write('second_order',second)
    d=list(csv.DictReader(open('predictions.csv')))
    for name in ['test17_C_box','test17_D_box','test17_E_box','test17_E6_box','test17_F6_box','anchor_E6','anchor_E','OPE_FFK3_E6_8','test17_E6_boxP']:
        for k in HOLD+['s31','e20','e31','e33']:
            subset=[r for r in d if r['level']==k and r['name']==name and float(r['N'])>17]
            assert len(subset)==4
            if any(r['participated']=='True' for r in subset):continue
            x=np.array([float(s['resid']) for s in subset])
            rel=np.array([float(s['ratio_pred'])/float(s['ratio_obs'])-1 for s in subset])
            compare.append(dict(name=name,level=k,rms=rms(x),relative_rms=rms(rel),
                **{'N'+str(int(float(s['N']))):float(s['resid']) for s in subset}))
    write('hold_big',compare)
    print('second order')
    for t in second:
        if t['ope']=='CB' and t['Nmin']==8:
            print(t['model'],t['Nmax'],t['second'],*[round(float(t[k]),6) for k in ['sigma','epsilon','train','hold','next_hold']])
    print('large N')
    for q in compare:
        if q['name']=='test17_E6_box':print(q['level'],round(q['rms'],6),round(q['relative_rms']*100,4))
    for a in list(csv.DictReader(open('fits.csv'))):
        if a['name'] in ('anchor_E6','anchor_E','test17_E6_box','OPE_FFK3_E6_8','chain_E6','chain_E','chain_C','chain_D','anchor_C','win16','win12','win8','no_scan8','win10','win14','no_scan16','no_scan12','anchor_F6','no_scan10','no_scan14','OPE_Hu_E6_8'):
            report.append({k:a[k] for k in ['name','Nmin','Nmax','extra','source','sigma','epsilon','ds','de','hc','h0_17','train','hold','e1','e22','s33','next_hold','active']})
    write('summary',report)
    Path('versions.json').write_text(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,PyPDF2=PyPDF2.__version__,matplotlib=matplotlib.__version__),indent=2))
if __name__=='__main__':additional()

