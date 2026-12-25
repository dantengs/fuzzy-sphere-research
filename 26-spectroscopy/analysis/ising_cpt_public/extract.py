"""Recover physical coordinates from Matplotlib PDF paths, no raster fitting."""
import re, math, csv, ast, hashlib, json, sys
from pathlib import Path
from collections import defaultdict
import numpy as np
import PyPDF2 as pdf
def write(name,rows):
    with open(name+'.csv','w',newline='',encoding='utf8') as fp:
        w=csv.DictWriter(fp,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        w.writerows(rows)
def source(g):
    p=next(Path("Figs").glob(g))
    return pdf.PdfReader(p).pages[0].get_contents().get_data().decode('latin1')
def fig8():
    NN=[*range(6,18),20,24,28,32]
    points=[]
    y0=36.2376
    dy=429.6744/7.4
    tags={1:[['s','s20'],['s1','s31'],['s22'],['s33'],[]],
          0:[['vac','e','e20','ep'],['e1','e31'],['T','e22','T2'],['T3','e33'],[]]}
    out={n:dict(N=n,h=3.16) for n in NN}
    xx=[]
    for p in (1,0):
        buf=source('*p_%s*'%p)
        for b in re.split(r'Q\s*q\s+',buf):
            m=re.match(r'([\d.]+) 36.2376 150.5454545455 429.6744 re W n',b)
            if not m:continue
            L=round((float(m.group(1))-54)/(210.7636363636))
            path=re.findall(r'1 0 0 1 ([-.0-9]+) ([-.0-9]+) cm /(M\d+) Do',b)
            if not path:
                # Inline regular pentagons in MPS panels. Centroid, not the top vertex.
                polys=re.findall(r'([\d.]+ [\d.]+ m\n(?:[\d.]+ [\d.]+ l\n){4})h\s+S',b)
                if not polys:continue
                pts=np.array([[[float(v) for v in r.split()[:2]] for r in poly.strip().splitlines()] for poly in polys])
                centers=pts.mean(axis=1)
                if np.max(np.abs(np.linalg.norm(pts-centers[:,None,:],axis=2)-2.5))>1.e-5:continue
                path=[(centers[0,0],y,'pentagon') for y in np.diff(centers[:,1],prepend=0)]
            x=float(path[0][0])-L*210.7636363636
            if not p==1 or L!=0:
                ix=np.argmin(abs(np.array(xx)-x))
                if abs(xx[ix]-x)>2e-6: continue
            elif 138<x<201:
                xx.append(x)
                ix=len(xx)-1
            else:continue
            if not xx:continue
            n=NN[ix]
            yy=(np.cumsum([float(a[1]) for a in path])-y0)/dy-.2
            if not np.all(np.diff(yy)>0):continue
            for r,val in enumerate(yy):
                field=tags[p][L][r] if r<len(tags[p][L]) else ''
                points.append(dict(N=n,parity=1-2*p,L=L,rank=r,field=field,energy=val,marker=path[r][2]))
                if field:
                    assert field not in out[n],(p,n,L,field)
                    out[n][field]=val
    write('fig8_paths',points)
    write('spectrum',list(out.values()))
    return out
def ope():
    lines=Path('OPECoefficientsMatrix.m').read_text('utf8').replace(r'\[Sigma]','s').replace(r'\[Epsilon]','e')
    tabs=[]
    for line in lines.splitlines():
        if not line.startswith('Table['):continue
        a=line.split('=',1)[1].split('[[n-7]]')[0]
        assert a.endswith('}')
        tab=ast.literal_eval(a.replace(chr(96),'').replace('*^','e').replace('{','[').replace('}',']'))
        assert len(tab)==9
        tabs.append(tab)
    def get(i,j,r,c):
        t=tabs[i][j]
        return next(row[t[0].index(c,1)] for row in t[1:] if row[0]==r)
    rows=[]
    for j in range(9):
        d=dict(N=j+8)
        for r in ['e','ep','C','Tp','T','e6']:
            d['ss'+r]=get(0,j,r,'s')
            d['ee'+r]=get(1,j,r,'e')
        d['sse_alt']=get(2,j,'s','s')
        rows.append(d)
    write('ope_raw',rows)
    return rows

def paths(g):
    t=source(g)
    for j,m in enumerate(re.finditer(r'((?:[\d.]+ [\d.]+ m\n)(?:[\d.]+ [\d.]+ l\n){3,})\s*S',t)):
        path=np.array([[float(v) for v in line.split()[:2]] for line in m[1].strip().splitlines()])
        yield j,path,t[m.start()-120:m.start()].strip().replace('\n',' ')

def fig10():
    # Series order in each panel from figure legend. Thick ED and thin CPT used separately.
    pts=[dict(N=17,h=h) for h in [3.13,3.14,3.15,3.16]]
    groups=[(1,10,'s s1 s20 s22 s31 s33'),(19,25,'e e1 e20 e22 e31 e33'),(31,36,'T T2 T3'),(41,49,'ep')]
    for j,p,head in paths('*N_17*'):
        for a,c,g in groups:
            for k in g.split():
                ix=g.split().index(k)
                if j not in (a+ix,c+ix):continue
                assert ('1.5 w' in head)==(j==a+ix)
                assert len(p)==4 and np.allclose(np.diff(p[:,0]),30.326087)
                for r,y in zip(pts,p[:,1]):
                    r[('' if j==a+ix else 'thin_')+k]=(y-56.9448)*7.6/398.6136-.05
    write('fig10',pts)
    return pts

def fig11():
    dd={}
    for j,p,head in paths('*dependenc*'):
        if j>=72:continue
        row,k=divmod(j,24)
        if k<12 and k%2: continue
        op=0 if k<12 else (k//6-1)
        assert len(p)==9 and '1.5 w' in head and np.allclose(np.diff(p[:,0]),18.542796)
        n=6+2*(k//2 if k<12 else k%6)
        v0=[2.5,4.75,6][row]
        for i,y in enumerate(p[:,1]):
            h=(26+i)/10
            d=dd.setdefault((v0,n,h),dict(V0=v0,N=n,h=h))
            d[['u','w','z'][op]]=((y-(755.07-237.65*row))/178.17-.5)*(.6 if op==0 else .3)
    write('fig11',list(dd.values()))
    return dd

def check(t,f):
    z=dict(s=.52428857,s1=1.50941793,s20=2.51722181,s22=2.55937503,s31=3.50635346,s33=3.6059226,
           e=1.41355766,e1=2.40776449,e20=3.47303235,e22=3.41455749,e31=4.55437869,e33=4.38113022,
           T2=4.07392075,T3=4.03219819,ep=3.83772859)
    audit=[]
    for n,target in [(16,z),(17,f[-1])]:
        for k in z:
            a=3*t[n][k]/t[n]['T']
            b=3*target[k]/target.get('T',3)
            audit.append(dict(N=n,field=k,from8=a,reference=b,error=a-b))
        print(n,'max differences',sorted([(round(abs(i['error']),8),i['field']) for i in audit if i['N']==n])[-5:])
    write('check',audit)
    assert max(abs(r['error']) for r in audit)<2e-8

if __name__=='__main__':
    tab=fig8()
    assert all(len(t)==19 and abs(t['vac'])<1e-9 for t in tab.values())
    print([(n,len(d)) for n,d in tab.items()])
    f=fig10(); check(tab,f)
    print(f[-1]['s'],f[-1]['thin_s'])
    print(fig11()[4.75,16,3.2])
    ope()
    Path('sources.json').write_text(json.dumps({str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [*Path().glob('*.tar.gz'),*Path('Figs').glob('3D*.pdf'),Path('OPECoefficientsMatrix.m')]},indent=2))

