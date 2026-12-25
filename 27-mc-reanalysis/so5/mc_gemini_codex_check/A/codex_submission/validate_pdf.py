"""Independent check by comparing rotation-free PDF right panels against left data."""
from common import *
import pdfplumber
def validate():
    rows=[]
    for i,(index,width,xend,ybegin) in enumerate([(162,4,.6,-.4),(146,2,.4,-.1),(444,2,.35,-.1),(742,2,.4,-.1),(1040,2,.6,-.5)]):
        with pdfplumber.open('sources/'+('figs1' if i else 'fig2')+'.pdf') as pdf:
            p=pdf.pages[0]
            first,last=p.lines[index],p.lines[index+width-1]
            x0,x1=first['x0'],last['x0']
            y0,y1=p.lines[index+width]['y0'],p.lines[index+width+(1 if i else 2)]['y0']
            yend=.1 if i else 0
            tr=[d for d in p.curves if d['x0']>=x0 and len(d['pts'])==16][max(i-1,0)*7:][:6]
            for (a,b),d in zip([(0,1),(1,2),(2,3),(3,5),(4,6),(5,7)],tr):
                dx=.5*np.log(N[b]/N[a])
                for k,(x,t) in zip(np.argsort(g[i,a]+g[i,b]), d['pts']):
                    y=p.height-t
                    pdfbeta=ybegin+(y-y0)*(yend-ybegin)/(y1-y0)
                    pdfg=(x-x0)*xend/(x1-x0)
                    segments=[l for l in p.lines if l['stroking_color']==d['stroking_color'] and abs(l['x0']-x)<1e-6 and abs(.5*(l['y0']+l['y1'])-y)<1e-5 and l['width']==0]
                    assert len(segments)==1
                    pdferr=segments[0]['height']*.5*(yend-ybegin)/(y1-y0)
                    rows.append(dict(panel=panels[i],N0=N[a],N1=N[b],j=k+1,
                        delta_g=pdfg-.5*(g[i,a,k]+g[i,b,k]),
                        delta_beta=pdfbeta-(g[i,b,k]-g[i,a,k])/dx,
                        delta_sigma=pdferr-np.hypot(sigma[i,b,k],sigma[i,a,k])/dx))
    csvfile('pdf_independent_check.csv',rows)
    assert len(rows)==480
    for var in ('delta_g','delta_beta','delta_sigma'):
        assert max(abs(r[var]) for r in rows)<1e-6
        print(var,max(abs(r[var]) for r in rows),sum(abs(r[var])>1e-6 for r in rows))
if __name__=='__main__':
    validate()

