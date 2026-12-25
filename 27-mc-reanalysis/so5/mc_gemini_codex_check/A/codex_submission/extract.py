"""Parse original PDF vectors, pairing coloured line segments, curves and marker centres."""
import csv, hashlib, json, math
from pathlib import Path
import pdfplumber
sizes = [7, 13, 25, 49, 69, 97, 137, 193]
# id, PDF, tick index for x=0, printed bottom y tick (top = 0.9), (gamma, gamma')
spec = [('M', 'fig2', 1, .5, 7/8, 3/8), ('S1','figs1',2,.5,1,1/2),
        ('S2','figs1',300,.6,1,7/12), ('S3','figs1',598,.5,7/8,1/2),
        ('S4','figs1',896,.4,7/8,3/8)]

def extract():
    checks, rows = {}, []
    with pdfplumber.open('sources/figs1.pdf') as pdf:
        # Compare markers in upper two-column legend in printed reading order.
        legend = [pdf.pages[0].curves[i] for i in range(136,152,2)]
        colors = [d['stroking_color'] for d in legend]
        assert len(set(colors)) == 8
        checks['legend'] = [(n,d['x0'],d['y0'],d['stroking_color']) for n,d in zip(sizes,legend)]
    for panel, file, ix, qlow, a, b in spec:
        with pdfplumber.open('sources/'+file+'.pdf') as pdf:
            p = pdf.pages[0]
            x0, xm, x1 = [l['x0'] for l in p.lines[ix:ix+3]]
            assert abs((x1 + x0)/2 - xm) < 1e-6
            y0,y1 = [l['y0'] for l in p.lines[ix+3:ix+5]]
            assert all(abs(l['width']-3.5)<1e-7 for l in p.lines[ix+3:ix+5])
            slope = (.9 - qlow)/(y1 - y0)
            q = lambda y: qlow + (y-y0)*slope
            err_xy = err_mark = err_grid = 0.
            # Each panel has 8 polylines, each with 16 points and 16 circular markers.
            tracks = [(k,d) for k,d in enumerate(p.curves)
                      if d['stroking_color'] in colors and len(d['pts'])==16 and d['x0']<x1
                      and abs((d['y0']+d['y1']-y0-y1)/2) < (y1-y0)*.8]
            assert len(tracks)==8 and [d['stroking_color'] for _,d in tracks]==colors
            for n,(k,d) in zip(sizes,tracks):
                for j,(x,top) in enumerate(d['pts'],1):
                    y=p.height-top
                    target=j/32 if j<16 else 255/512
                    err_grid=max(err_grid,abs(target-.5*(x-x0)/(x1-x0)))
                    marker=p.curves[k+j]
                    err_mark=max(err_mark,abs((marker['x0']+marker['x1'])/2-x),abs((marker['y0']+marker['y1'])/2-y))
                    assert len(marker['pts'])==10
                    candidates=[(m,l) for m,l in enumerate(p.lines)
                                if l['width']==0 and l['stroking_color']==d['stroking_color']
                                and abs(l['x0']-x)<1e-6 and abs((l['y0']+l['y1'])/2-y)<1e-5]
                    assert len(candidates)==1
                    m,l=candidates[0]
                    err_xy=max(err_xy,abs((l['y0']+l['y1'])/2-y))
                    assert l['height']>0 and 0<q(y)<1
                    rows.append(dict(panel=panel,gamma=a,gamma_prime=b,N=n,j=j,theta_pi=target,
                                     Q=q(y),sigma=l['height']*slope/2,poly_id=k,line_id=m,
                                     x=x,y=y,ymin=l['y0'],ymax=l['y1']))
            unitary=math.sin(math.pi*b/2)/math.sin(math.pi*a/2)
            ref=min((q(l['y0']) for l in p.lines if abs(l['width']-x1+x0)<1e-6 and l['stroking_color']==0),key=lambda q: abs(q-unitary))
            checks[panel]=dict(x0=x0,x1=x1,ylow=y0,yhigh=y1,qlow=qlow,qhigh=.9,scale=slope,
                               max_poly_to_bar_pt=err_xy,max_marker_pt=err_mark,max_grid_pi=err_grid,
                               unitarity=unitary,black_line_Q=ref)
            assert err_xy<1.1e-6 and err_mark<1.1e-6 and err_grid<1e-8 and abs(ref-unitary)<2e-8
    assert len(rows)==640
    for col in ['Q','sigma']:
        dev=max(abs(r[col]-s[col]) for r,s in zip(rows[:128],rows[-128:]))
        # Duplicate panels disagree in two pairs beyond six-decimal PDF rounding.
        diff=[(r['N'],r['j'],r[col],s[col]) for r,s in zip(rows[:128],rows[-128:]) if abs(r[col]-s[col])>2e-8]
        assert [v[:2] for v in diff] == [(25,16),(49,16)]
        checks['M_S4_over_2e-8_'+col]=diff
        checks['M_S4_max_'+col]=dev
    checks['files_sha256']={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in Path('sources').iterdir() if f.is_file()}
    checks['pdfplumber_version']=pdfplumber.__version__
    Path('geometry.json').write_text(json.dumps(checks, indent=2))
    with open('vectors.csv','w',newline='') as out:
        wr=csv.DictWriter(out,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    print('Validated 640 rows.')
if __name__=='__main__':
    extract()

