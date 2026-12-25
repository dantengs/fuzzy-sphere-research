"""Independent vector digitization. All coordinates in pt from lower left."""
import csv, json, math, hashlib
from pdfminer.pdfdocument import PDFDocument
from pdfminer.pdfparser import PDFParser
from pdfminer.pdfpage import PDFPage
from pdfminer.pdftypes import resolve1
import pdfplumber as pdf
from pathlib import Path

NORB = [7, 13, 25, 49, 69, 97, 137, 193]
RATIOS = {'F2': (7/8, 3/8), 'S1a': (1, 1/2), 'S1b': (1, 7/12),
          'S1c': (7/8, 1/2), 'S1d': (7/8, 3/8)}
# Rows of S1 ordered top to bottom, all in left column (a).
YTICK = {'F2': 0.5, 'S1a': 0.5, 'S1b': 0.6, 'S1c': 0.5, 'S1d': 0.4}


def chord(panel):
    gamma, gp = RATIOS[panel]
    return math.sin(math.pi*gp/2)/math.sin(math.pi*gamma/2)


def check_stream(name):
    page_num, image = (3, "Im2") if name=="fig2" else (13,"Im6")
    with open('sources/2612.27410v1.pdf','rb') as f, open('sources/'+name+'.pdf','rb') as g:
        page = list(PDFPage.create_pages(PDFDocument(PDFParser(f))))[page_num-1]
        fig, = PDFPage.create_pages(PDFDocument(PDFParser(g)))
        stream = resolve1(resolve1(page.resources["XObject"])[image]).get_data()
        assert stream == resolve1(fig.contents[0]).get_data()
        return dict(page=page_num,object=image,bytes=len(stream),sha256=hashlib.sha256(stream).hexdigest())


def parse(name):
    main = name == "fig2"
    filename = 'sources/' + name + '.pdf'
    with pdf.open(filename) as book:
        page, = book.pages
        # Legend order from text and corresponding graphic keys (two columns).
        if main:
            keys = [z for z in page.lines if abs(z['height']-8.5)<1e-6 and z['x0']<200]
        else:
            keys = [z for z in page.curves if abs(z['width']-8.5)<1e-6 and
                    z['x0'] < 115 and z['y0']>285]
        keys.sort(key=lambda z: (z['x0'], -z['y0']))
        colors = [z['stroking_color'] for z in keys]
        assert len(set(colors)) == len(keys) == len(NORB)
        axes = sorted([z for z in page.rects if 1 < z['x0'] < 33 and z['height']>45],
                      key=lambda z: -z['y0'])
        panels = ['F2'] if main else ['S1a', 'S1b', 'S1c', 'S1d']
        assert len(axes)==len(panels)
        results, log = [], {}
        for panel, ax in zip(panels, axes):
            xl, xr = ax['x0'], ax['x1']
            yb, yt = ax['y0'], ax['y1']
            region = [(i,z) for i,z in enumerate(page.lines) if
                      xl <= z['x0'] <= z['x1'] <= xr and yb<=z['y0']<=z['y1']<=yt]
            yt0, yt1 = sorted(z['y0'] for _,z in region if z['x0']==xl and
                             abs(z['width']-3.5)<1e-6 and z['height']==0)
            xticks = sorted(z['x0'] for _,z in region if z['y0']==yb and
                            abs(z['height']-3.5)<1e-6 and z['width']==0)
            assert len(xticks)==3 and abs(xticks[1]-(xl+xr)/2)<1e-6
            assert xticks[0]==xl and xticks[2]==xr
            slope = (0.9-YTICK[panel])/(yt1-yt0)

            def qval(y):
                return YTICK[panel] + slope*(y-yt0)

            ub, = [qval(z['y0']) for _,z in region if z['x0']==xl and z['x1']==xr
                   and z['stroking_color']==0.0 and z['dash'] and z['dash'][0]]
            assert abs(ub-chord(panel))<3e-8
            log[panel] = dict(source=filename, x_ticks=xticks, y_ticks=[yt0,yt1],
                              q_ticks=[YTICK[panel],0.9], dQ_dy=slope,
                              rgb_keys=dict(zip(NORB,colors)), gamma_gp=RATIOS[panel],
                              unitarity_read=ub, unitarity_formula=chord(panel),
                              Qstar=chord(panel)**(2*0.613735))
            for n,color in zip(NORB, colors):
                (ic, curve), = [(j,z) for j,z in enumerate(page.curves) if z['stroking_color']==color
                       and len(z['pts'])==16 and yb<=z['y0'] and z['y1']<=yt
                       and xl<=z['x0'] and z['x1']<=xr]
                bars = sorted([(i,z) for i,z in region if z['width']==0 and
                        z['stroking_color']==color and z['height']>0 and z['x0'] in {x for x,_ in curve['pts']}],key=lambda t:t[1]['x0'])
                assert len(bars)==16
                for j,((x,t),(ib,z)) in enumerate(zip(curve['pts'],bars),1):
                    theta = (x-xl)/(xr-xl)/2
                    grid = min(16*j,255)/512
                    assert abs(theta-grid)<1e-8 and x==z['x0']
                    y = page.height-t
                    marker = page.curves[ic+j]
                    xm = (marker['x0']+marker['x1'])/2
                    ym = (marker['y0']+marker['y1'])/2
                    assert len(marker['pts'])==10 and max(abs(x-xm),abs(y-ym))<1e-6
                    q = qval(y)
                    sigma = (z['y1']-z['y0'])*slope/2
                    dq = q - qval((z['y1']+z['y0'])/2)
                    assert 0 < q < 1 and sigma>0 and abs(dq)<2e-8
                    results.append(dict(panel=panel,N=n,j=j,theta_pi=grid,Q=q,sigma=sigma,
                        theta_pi_read=theta,x_pt=x,y_pt=y,ylo_pt=z['y0'],yhi_pt=z['y1'],
                        dQ_mid=dq,dQ_marker=q-qval(ym),curve_id=ic,line_id=ib))
        return results, log


if __name__=="__main__":
    d1,l1 = parse("fig2")
    d2,l2 = parse("figs1")
    data = d1+d2
    assert len(data)==len({(z['panel'],z['N'],z['j']) for z in data})==640
    # Keep any discrepancies in these nominally identical panels, never average them.
    pairs = list(zip(d1,d2[-128:]))
    assert all(x['N']==y['N'] and x['j']==y['j'] for x,y in pairs)
    differences = [dict(N=x['N'],j=x['j'],delta_Q=x['Q']-y['Q'],delta_sigma=x['sigma']-y['sigma'])
                   for x,y in pairs if max(abs(x[k]-y[k]) for k in ['Q','sigma']) > 5e-8]
    stat = dict(duplicate_differences_above_5e_8=differences)
    for key in ['Q','sigma']:
        stat[key+'_max_duplicate_error'] = max(abs(x[key]-y[key]) for x,y in zip(d1,d2[-128:]))
        stat[key+'_max_error_below_threshold'] = max(abs(x[key]-y[key]) for x,y in pairs if abs(x[key]-y[key])<=5e-8)
    stat.update(stream_checks={name:check_stream(name) for name in ["fig2","figs1"]},
                max_abs_dQ_marker=max(abs(z['dQ_marker']) for z in data),
                max_abs_dQ_mid=max(abs(z['dQ_mid']) for z in data),
                max_abs_dtheta_pi=max(abs(z['theta_pi']-z['theta_pi_read']) for z in data),
                min_sigma=min(z['sigma'] for z in data),max_sigma=max(z['sigma'] for z in data))
    panel_names=dict(zip(RATIOS, ['fig2_a']+['figs1_r'+str(i) for i in range(4)]))
    with open("points.csv","w",newline="") as f:
        w = csv.DictWriter(f, fieldnames=['panel','N','j','Q','sigma'], extrasaction='ignore')
        w.writeheader()
        w.writerows([{**row,'panel':panel_names[row['panel']]} for row in data])
    with open("digitized.csv","w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=data[0].keys())
        w.writeheader()
        w.writerows(data)
    Path('calibration.json').write_text(json.dumps(dict(axes={**l1,**l2},checks=stat),indent=2))
    print(stat)
