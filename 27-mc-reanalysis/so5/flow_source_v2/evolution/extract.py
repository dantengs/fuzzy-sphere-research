"""Extract native vector data only. Never render Fig. 2 or read the manuscript."""
import csv, json, hashlib, sys, tarfile
from pathlib import Path
from fractions import Fraction

sys.path.append(r'E:\CodeXFiles\DQCP_vstmixing\literature_review_2612_27410\python_deps')
import pymupdf as pdf

for rec in json.loads(Path("PLAN.lock.json").read_text(encoding="utf-8"))["sha256"]:
    f=Path(rec["Path"].split("\\")[-1])
    assert hashlib.sha256(f.read_bytes()).hexdigest().upper()==rec["Hash"]
with tarfile.open("source.tar") as archive:
    for f in ["fig2.pdf","figs2.pdf"]:
        assert archive.extractfile(f).read()==Path(f).read_bytes()
p=pdf.open("fig2.pdf")[0]
p2=pdf.open("figs2.pdf")[0]
words=p.get_text("words")
ds=p.get_drawings()
black=(0.,0.,0.)
xs=sorted(d['rect'].x0 for d in ds if d['color']==black and d['rect'].width==0 and
          d['rect'].y0>115 and d['rect'].x0<206 and abs(d['rect'].height-3.5)<.001)
ys=sorted((d['rect'].y0 for d in ds if d['color']==black and d['rect'].height==0 and
          d['rect'].x1<34 and abs(d['rect'].width-3.5)<.001),reverse=True)
assert len(xs)==3 and len(ys)==2 and abs(xs[1]-(xs[0]+xs[2])/2)<.002
for pos,label in zip(xs[::2],("0","π/2")):
    assert any(y>125 and w==label and abs((x+u)/2-pos)<.01 for x,y,u,v,w,*_ in words)
for pos,label in zip(ys,("0.5","0.9")):
    assert any(x<25 and w==label and abs((y+v)/2-pos)<1.1 for x,y,u,v,w,*_ in words)
def Q(y): return .5+.4*(y-ys[0])/(ys[1]-ys[0])
theta_labels=sorted((x,y,w) for x,y,u,v,w,*_ in p2.get_text("words")
                    if 50<x<105 and 42<y<120 and "π/" in w)
def parse_angle(w):
    num,den=w.split("π/")
    return float(Fraction(int(num or "1"),int(den)))
thetas=[parse_angle(w) for x,y,w in theta_labels]
assert thetas==[i/32 for i in range(1,16)]+[255/512]
grid=[xs[0]+2*t*(xs[2]-xs[0]) for t in thetas]
legend=sorted((x,y,int(w)) for x,y,u,v,w,*_ in words if 145<x<188 and 19<y<58 and w.isdigit())
assert [n for x,y,n in legend]==[7,13,25,49,69,97,137,193]
rgb_by_n={}
points=[]
geom=[]
for xl,yl,n in legend:
    matches=[d for d in ds if d['type']=="fs" and d["color"]==black and
             abs(d['rect'].x0+10.475-xl)<.02 and abs(d['rect'].y0-yl-2.25)<.02 and
             abs(d['rect'].width-2.25)<.002]
    assert len(matches)==1
    rgb=rgb_by_n[n]=matches[0]["fill"]
    path=[d for d in ds if d["color"]==rgb and len(d["items"])==15 and d['rect'].x1<198]
    assert len(path)==1
    curve=[path[0]["items"][0][1]]+[v for line,u,v in path[0]["items"]]
    for x,t,vertex in zip(grid,thetas,curve,strict=True):
        bars=[d["rect"] for d in ds if d["color"]==rgb and d["rect"].width==0 and abs(d["rect"].x0-x)<.002]
        circles=[d["rect"] for d in ds if d["fill"]==rgb and len(d["items"])==8 and abs((d["rect"].x0+d["rect"].x1)/2-x)<.002]
        assert len(bars)==len(circles)==1
        bar,circle=bars[0],circles[0]
        cy=(circle.y0+circle.y1)/2
        by=(bar.y0+bar.y1)/2
        cx=(circle.x0+circle.x1)/2
        ex=max(x,vertex.x,bar.x0,cx)-min(x,vertex.x,bar.x0,cx)
        ey=max(by,cy,vertex.y)-min(by,cy,vertex.y)
        q=Q(by)
        h=(Q(bar.y0)-Q(bar.y1))/2
        assert ex<.002 and ey<.002 and h>0 and 0<q<1
        geom.append(dict(n=n,theta=t,x_plot=bar.x0,y_top=bar.y0,y_bottom=bar.y1,
                         circle_center=[cx,cy],line_point=list(vertex),dx=ex,dy=ey))
        points.append([n,t,q,h])
assert len(set(rgb_by_n.values()))==8 and len(points)==128
with open("input.csv","w",newline="",encoding="utf-8") as f:
    out=csv.writer(f)
    out.writerow(["Norb","theta_over_pi","Q","halfwidth"])
    out.writerows(points)
meta=dict(pymupdf=pdf.version,x_ticks=xs,y_ticks=ys,theta_labels=theta_labels,legend=rgb_by_n,
          n=len(points),dx_max=max(p['dx'] for p in geom),dy_max=max(p['dy'] for p in geom),
          q_disagreement_max=max(p['dy'] for p in geom)*.4/(ys[0]-ys[1]),
          min_halfwidth=min(row[3] for row in points),max_halfwidth=max(row[3] for row in points))
print(meta['n'],meta['dx_max'],meta['dy_max'])
Path("extraction.json").write_text(json.dumps(dict(meta=meta,geometry=geom),indent=2),encoding="utf-8")

