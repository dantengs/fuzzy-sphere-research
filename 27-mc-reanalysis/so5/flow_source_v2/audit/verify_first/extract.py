"""Reconstruct data only from calibrated v1 vector graphics. Run from the audit directory."""
import csv
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np

pdf = '2612.27410v1.pdf'
assert hashlib.sha256(Path(pdf).read_bytes()).hexdigest() == '8dd5dedccf6f69323910fd67d9eb1e409139886810c65950a858f2fbe06077da'
def export(path, rows):
    with open(path, 'w', newline='', encoding='utf8') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def labels(page_number):
    num=str(page_number)
    bb = subprocess.check_output(['pdftotext', '-bbox','-f',num,'-l',num,pdf,'-'])
    for w in ET.fromstring(bb).find('.//{*}page'):
        x,y=float(w.get('xMin')),float(w.get('yMin'))
        token=w.text
        if page_number==14 and 106<x<150 and 94<y<165 and re.fullmatch(r'\d*π/\d+',token):
            yield x,y,token
        if page_number==3 and 213<x<243 and 69<y<100 and re.fullmatch(r'[1-9]\d{0,2}',token):
            yield x,y,int(token)
        if page_number==3 and 490<x<492 and 77<y<142 and re.fullmatch(r'\(\d+,\d+\)',token):
            yield x,y,tuple(map(int,re.findall(r'\d+',token)))

def ordering(lab):
    return (round(lab[0]),lab[1])
aa=sorted([t for t in labels(3) if isinstance(t[2],int)], key=ordering)
bb=sorted([t for t in labels(3) if isinstance(t[2],tuple)], key=ordering)
angles=sorted(labels(14),key=ordering)
theta=[Fraction(t.replace('π','1') if t.startswith('π') else t.replace('π','')) for _,_,t in angles]
assert len(aa)==8 and len(bb)==6 and len(theta)==16 and sorted(set(theta))==theta

def numbers(s):
    return np.array([float(x) for x in re.findall(r'-?[0-9.]+(?:[eE][+-]?\d+)?', s)])
def sw(p):
    m=re.search(r'stroke-width:([0-9.]+)',p.get('style'))
    return float(m.group(1)) if m else 0.
def rgb(p):
    m=re.search(r'rgb\((.*?)\)',p.get('style'))
    return m.group(1) if m else ''
def matrix(p):
    return numbers(p.get('transform','matrix(1,0,0,1,0,0)'))
def coords(p, expansion):
    xy=numbers(p.get('d')).reshape(-1,2)
    a,b,c,d,e,f=matrix(p)
    return (xy@np.array([[a,b],[c,d]])+[e,f])/expansion
def absmax(x):
    return float(np.max(np.abs(x)))
def read_panel(scale):
    fn='fig2.svg' if scale==1 else f'fig2_{scale}.svg'
    if not Path(fn).is_file():
        subprocess.run(['pdftocairo','-svg','-f','3','-l','3','-paperw',str(612*scale),
                        '-paperh',str(792*scale),'-expand','-nocenter',pdf,fn], check=True)
    P=ET.parse(fn).getroot()[1].findall('.//{*}path')
    def xy(i):
        return coords(P[i],scale)
    tick=[i for i,p in enumerate(P) if sw(p)==.8 and rgb(p)=='0%,0%,0%' and
          p.get('d').count('L')==1 and np.linalg.norm(np.diff(xy(i),axis=0))<5]
    assert len(tick)==12
    def calibrate(idx, axis, values):
        t=[float(xy(i)[0,axis]) for i in idx]
        m,b=np.polyfit(values,t,1)
        return dict(axis=axis, tick_values=values, tick_pt=t, points_per_unit=m, origin_pt=b,
                    residual_pt=absmax(np.polyval([m,b],values)-t))
    # Tick labels read on page 3. The middle unlabeled tick on a is a validation point.
    axes=dict(ax=calibrate([tick[0],tick[2]],0,[0,.5]),ay=calibrate(tick[3:5],1,[.5,.9]),
              bx=calibrate(tick[5:9],0,[0,.2,.4,.6]),by=calibrate(tick[9:12],1,[-.4,-.2,0]))
    def value(axis,t):
        return float((t-axes[axis]['origin_pt'])/axes[axis]['points_per_unit'])
    axes['ax']['middle_tick_residual_pt']=abs(xy(tick[1])[0,0]-np.mean(axes['ax']['tick_pt']))
    connectors=[i for i,p in enumerate(P) if sw(p) in (.8,.6,2.2) and p.get('d').count('L')==15]
    assert len(connectors)==15
    markers=[i for i,p in enumerate(P) if (sw(p)==.4 and p.get('d').count('C')==8) or
             (sw(p)==1.4 and p.get('d').count('L')==3)]
    center=np.array([matrix(P[i])[4:]/scale for i in markers])
    bars=[i for i,p in enumerate(P) if sw(p) in (.8,2.2) and p.get('d').count('L')==1
          and 'linecap:butt' in p.get('style') and (rgb(p)!='0%,0%,0%' or sw(p)==2.2)
          and abs(np.diff(xy(i)[:,0])[0])<.01]
    symbols=set()
    barset=set()
    rows={'a':[], 'b':[], 'fit':[]}
    series={}
    for idx in connectors:
        p=P[idx]
        panel={.8:'a',.6:'b',2.2:'fit'}[sw(p)]
        axis='a' if panel=='a' else 'b'
        color=rgb(p)
        eligible=[i for i in bars if rgb(P[i])==color]
        assert len(eligible)==17
        legend=max(eligible,key=lambda i:xy(i)[0,0]) if panel!='a' else next(
            i for i in eligible if abs(xy(i)[0,1]-xy(i)[1,1])>7 and xy(i)[0,1]<110)
        leg=xy(legend).mean(axis=0)
        eligible.remove(legend)
        if panel=='fit':
            name='fit (Norb>=25)'
            assert abs(leg[1]-154)<2
        else:
            x,y,name=min(aa if panel=='a' else bb,key=lambda z:np.linalg.norm(np.array(z[:2])-leg-[8,-3]))
            assert abs(x-leg[0]-8)<1 and abs(y-leg[1]+3)<1
        series[str(name)]=dict(rgb=color,legend_pt=list(leg),connector=idx)
        for j,(u,v) in enumerate(xy(idx)):
            ii=int(np.argmin(np.linalg.norm(center-[u,v],axis=1)))
            marker=markers[ii]
            assert marker not in symbols
            symbols.add(marker)
            mx,my=center[ii]
            bar=min(eligible, key=lambda i: np.linalg.norm(xy(i).mean(axis=0)-[mx,my]))
            assert bar not in barset
            barset.add(bar)
            bx,by=xy(bar).mean(axis=0)
            y1,y2=sorted(xy(bar)[:,1])
            assert y2>y1
            marker_mid=(xy(marker).min(axis=0)+xy(marker).max(axis=0))/2
            h=(y2-y1)/(2*abs(axes[axis+'y']['points_per_unit']))
            residuals=dict(marker_trace_pt=absmax(marker_mid-[mx,my]),bar_center_pt=absmax([bx-mx,by-my]),
                           connector_pt=absmax([mx-u,my-v]))
            if panel=='a':
                rec=dict(Norb=name,theta_over_pi=float(theta[j]),Q=value('ay',my),halfwidth=h,
                         tick_theta=value('ax',mx))
                residuals['angle_pt']=abs(rec['tick_theta']-rec['theta_over_pi'])*axes['ax']['points_per_unit']
            else:
                rec=dict(series=str(name),order=j+1,q_av=value('bx',mx),beta=value('by',my),halfwidth=h)
                if panel=='b':
                    rec.update(N1=name[0],N2=name[1],theta_over_pi_order_only=float(theta[j]))
            rec.update(marker_pt_x=mx, marker_pt_y=my, bar_y_top=y1,bar_y_bottom=y2,
                       svg_path_marker=marker,svg_path_bar=bar,svg_path_connector=idx,**residuals)
            rows[panel].append(rec)
    assert len(symbols)==len(barset)==240
    for panel in rows:
        for key in ('marker_trace_pt','bar_center_pt','connector_pt'):
            assert max(r[key] for r in rows[panel])<.05
    assert max(r['angle_pt'] for r in rows['a'])<.05
    return rows,axes,series
if __name__=='__main__':
    rows,axes,series=read_panel(1000)
    result=dict(python=sys.version, numpy=np.__version__,axes=axes,series=series,theta_source=angles)
    # A connector in panel b can be ordered by q_av rather than by theta.
    # Require independent, unique agreement of mapped (x,y) with exactly one panel a pair.
    # Bar consistency is tested only after the (x,y) assignment. Preserve the raw order column.
    raw={(r['Norb'],r['theta_over_pi']):r for r in rows['a']}
    paired=set()
    gaps=[]
    reordered=[]
    for r in rows['b']:
        n,m=r['N1'],r['N2']
        assert 0<n<m
        distances=[]
        for angle in map(float,theta):
            a,b=raw[n,angle]['Q'],raw[m,angle]['Q']
            dx=(r['q_av']-(1-(a+b)/2))*axes['bx']['points_per_unit']
            dy=(r['beta']-2*(a-b)/math.log(m/n))*axes['by']['points_per_unit']
            distances.append((math.hypot(dx,dy),angle))
        distances.sort()
        (d1,t),(d2,_)=distances[:2]
        assert d1<.05<d2 and (n,m,t) not in paired
        paired.add((n,m,t))
        gaps.append((d1,d2))
        r['theta_over_pi']=t
        if t!=r['theta_over_pi_order_only']:
            reordered.append([n,m,r['order'],t])
    assert len(paired)==96
    result['matching']=dict(max_mapped_distance_pt=max(z[0] for z in gaps), min_other_distance_pt=min(z[1] for z in gaps), reordered=reordered)
    for panel,p in rows.items():
        export(f'panel_{panel}.csv',p)
        result[panel]=dict(n=len(p),max_residual={k:max(row[k] for row in p) for k in p[0] if k.endswith('_pt')})
    for scale in [1,10]:
        check=read_panel(scale)[0]
        for k in rows:
            fields=['Q','halfwidth'] if k=='a' else ['q_av','beta','halfwidth']
            result[k][f'max_change_scale_{scale}']={
                f: max(abs(s[f]-t[f]) for s,t in zip(rows[k],check[k],strict=True)) for f in fields}
    table_a={(r['Norb'],r['theta_over_pi']):r for r in rows['a']}
    assert len(table_a)==128
    test=[]
    for r in rows['b']:
        n,m,t=r['N1'],r['N2'],r['theta_over_pi']
        a,b=table_a[n,t],table_a[m,t]
        h=math.log(m/n)/2
        q=1-(a['Q']+b['Q'])/2
        beta=(a['Q']-b['Q'])/h
        hw=math.hypot(a['halfwidth'],b['halfwidth'])/h
        test.append(dict(N1=n,N2=m,theta_over_pi=t,h=h,q_from_a=q,beta_from_a=beta,
                         hw_from_a_independent=hw,dx=r['q_av']-q,dy=r['beta']-beta,dhw=r['halfwidth']-hw,
                         dx_pt=abs(r['q_av']-q)*abs(axes['bx']['points_per_unit']),
                         dy_pt=abs(r['beta']-beta)*abs(axes['by']['points_per_unit']),
                         dhw_pt=abs(r['halfwidth']-hw)*abs(axes['by']['points_per_unit'])))
    result['a_to_b']={k:absmax([t[k] for t in test]) for k in ('dx','dy','dhw','dx_pt','dy_pt','dhw_pt')}
    assert max(result['a_to_b'][f] for f in ('dx_pt','dy_pt','dhw_pt'))<.05
    export('a_to_b.csv',test)
    Path('calibration.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    print(json.dumps({k:v for k,v in result.items() if k not in ('series','theta_source')},indent=2))

