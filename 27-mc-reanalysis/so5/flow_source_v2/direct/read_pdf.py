"""Direct coordinate recovery from the independently fetched arXiv PDF."""
import csv, hashlib, json, math, re, sys
from pathlib import Path
from fractions import Fraction
import numpy as np
try:
    import pymupdf
except ImportError:
    sys.path.append(r'E:\CodeXFiles\DQCP_vstmixing\literature_review_2612_27410\python_deps')
    import pymupdf

def sha(name):
    return hashlib.sha256(Path(name).read_bytes()).hexdigest().upper()

def readgrid(page):
    # S2 legend columns of eight entries
    labels=sorted((x,y,s) for x,y,_,_,s,*_ in page.get_text('words')
        if 105<x<165 and 93<y<170 and 'π/' in s)
    grid=[float(Fraction(t.replace('π','') if t[0]!='π' else t.replace('π','1'))) for _,_,t in labels]
    assert grid == [k/32 for k in range(1,16)]+[255/512]
    return grid

def calibrate(paths,x0):
    black=[d['rect'] for d in paths if d['color']==(0,0,0) and len(d['items'])==1]
    xt=sorted(r.x0 for r in black if x0-1<r.x0<x0+179 and r.width==0 and
              abs(r.height-3.245)<.01 and abs(r.y1-167.156)<.01)
    yt=sorted((r.y0 for r in black if abs(r.x0-x0)<1 and
               abs(r.width-3.245)<.01 and r.height==0),reverse=True)
    if x0==106:
        xs=[0,.25,.5]
        ys=[.5,.9]
    else:
        xs=[0,.2,.4,.6]
        ys=[-.4,-.2,0]
    assert len(xt)==len(xs) and len(yt)==len(ys)
    return dict(pixel_x=xt,pixel_y=yt,value_x=xs,value_y=ys,
                x=np.polyfit(xt,xs,1).tolist(),y=np.polyfit(yt,ys,1).tolist())

def center(path):
    a,b,c,d=path['rect']
    return (.5*(a+c),.5*(b+d))

def legend(page,paths):
    markers=[d for d in paths if d['fill'] is not None and len(d['items'])==8
        and abs(d['rect'].width-2.086)<.01]
    a,b={},{}
    for x,y,_,_,w,*_ in page.get_text('words'):
        if 210<x<245 and 68<y<103 and re.fullmatch('[0-9]{1,3}',w):
            key,d=int(w),a
        elif 489<x<492 and 77<y<141 and re.fullmatch(r'\(\d+,\d+\)',w):
            key,d=tuple(map(int,w.strip('()').split(','))),b
        else:
            continue
        (color,)=[v['fill'] for v in markers if abs(center(v)[0]-x+8.67)<.1 and abs(center(v)[1]-y-3.13)<.1]
        d[key]=color
    assert sorted(a)==[7,13,25,49,69,97,137,193]
    assert sorted(b)==[(7,13),(13,25),(25,49),(49,97),(69,137),(97,193)]
    return a,b,markers

def readpoints(color,paths,markers,cal):
    circles=[center(d) for d in markers if d['fill']==color]
    errors=[d['rect'] for d in paths if d['color']==color and len(d['items'])==1 and d['rect'].width==0]
    links,=[d['items'] for d in paths if d['color']==color and len(d['items'])==15]
    nodes=[links[0][1]]+[li[2] for li in links]
    assert len(circles)==17 and len(errors)==17
    vals=[]
    for a,b in nodes:
        x,y=min(circles,key=lambda v:math.hypot(v[0]-a,v[1]-b))
        x0,y0,x1,y1=min(errors,key=lambda v:math.hypot(v.x0-a,.5*(v.y0+v.y1)-b))
        err=max(math.hypot(x-a,y-b),math.hypot(x0-x,.5*(y0+y1)-y))
        assert err<.0001 and y1>y0
        vals.append((np.polyval(cal['x'],x),np.polyval(cal['y'],y),abs(cal['y'][0])*(y1-y0)/2,err))
    return vals

def main():
    lock=json.loads(Path('PLAN.lock.json').read_text(encoding='utf-8-sig'))
    assert lock['pdf']==sha('paper.pdf') and lock['plan']==sha('PLAN.md')
    doc=pymupdf.open('paper.pdf')
    page=doc[2]
    grid=readgrid(doc[13])
    paths=[d for d in page.get_drawings() if d['rect'].y1<185]
    a,b,markers=legend(page,paths)
    ca,cb=calibrate(paths,106),calibrate(paths,295)
    points={}
    errors=[]
    dx=[]
    with open('input.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['Norb','theta_over_pi','Q','halfwidth'])
        for n,color in sorted(a.items()):
            for i,(x,y,half,e) in enumerate(readpoints(color,paths,markers,ca)):
                assert abs(grid[i]-x)<1e-6
                dx.append(abs(grid[i]-x))
                points[n,i]=y,half
                errors.append(e)
                out.writerow([n,grid[i],y,half])
    checks=[]
    with open('fig2b_check.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['N1','N2','theta_over_pi','xPDF','dPDF','halfPDF','m','d','se','dx','dd','dhalf'])
        for (n1,n2),color in sorted(b.items()):
            h=.5*math.log(n2/n1)
            # B uses increasing m order, which need not follow angle order.
            found=readpoints(color,paths,markers,cb)
            ranking=sorted(range(16),key=lambda i:1-.5*(points[n1,i][0]+points[n2,i][0]))
            assert np.all(np.diff([row[0] for row in found])>0)
            for i,(x,y,half,e) in zip(ranking,found,strict=True):
                Q1,s1=points[n1,i]
                Q2,s2=points[n2,i]
                m=1-.5*(Q1+Q2)
                d=(Q1-Q2)/h
                se=math.hypot(s1,s2)/h
                diff=[x-m,y-d,half-se]
                out.writerow([n1,n2,grid[i],x,y,half,m,d,se,*diff])
                checks.append(diff)
                errors.append(e)
    meta=dict(pdf=sha('paper.pdf'),pymupdf=pymupdf.__version__,A=ca,B=cb,grid=grid,
              colors={str(k):v for k,v in (a|b).items()},count=len(points),
              count_b=len(checks),max_theta_over_pi_error=max(dx),max_alignment_error_pt=max(errors),
              max_abs_error_b_m_d_half=np.abs(checks).max(0).tolist())
    Path('extraction.json').write_text(json.dumps(meta,indent=2))
    print('points, checks, max theta diff, max alignment, B discrepancies:',len(points),len(checks),max(dx),max(errors),meta['max_abs_error_b_m_d_half'])
    assert np.abs(checks).max()<2e-5

if __name__=='__main__':
    main()
