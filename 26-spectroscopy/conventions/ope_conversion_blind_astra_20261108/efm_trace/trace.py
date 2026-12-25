from pathlib import Path
import re,json,ast
import math
base=Path('D:/WorkSpace/mathematica/cftboot_cluster/SO5_DQCP/vst_mixing/Proj_SO5_3d_L23_Evst_Gvst344_Gt32_Gother3_OPE_skydive_minS_ver4/EFM_v1')
out=Path(__file__).parent
def parts(s):
    depth=0;start=0;quoted=False
    for i,c in enumerate(s):
        if c=='"': quoted=not quoted
        if quoted:continue
        if c in '{[':depth+=1
        if c in '}]':depth-=1
        if c==',' and depth==0:yield s[start:i].strip();start=i+1
    yield s[start:].strip()
def read(p):
    s=p.read_text().replace('\\\n','').replace('\\\r\n','')
    rows=[]
    for row in parts(s.strip()[1:-1]):
        k,v=row.split('->',1)
        v=re.sub(r'`[0-9.]*','',v).replace('*^','e').replace('{','[').replace('}',']')
        rows.append((k.strip(),ast.literal_eval(v.strip())))
    return rows
raw=read(next(p for p in base.glob('EFM_SE_*.m') if not p.stem.endswith(('_poly','_spectrum'))))
spec=read(next(base.glob('Spectrum_*.m')))
raw=[r for r in raw if r[0]!='"objective"']
result=[]
for (j,rr),(ch,ss) in zip(raw,spec):
    assert len(rr)==len(ss),(j,ch)
    entries=[]
    for (x,a),(d,b) in zip(rr,ss):
        entries.append(dict(x=x,delta=d,raw=a,parsed=b,ratios=[v/u if u else None for u,v in zip(a,b)]))
    result.append(dict(raw_block=j,channel=ch,entries=entries))
(out/'direct_raw_parsed_pairs.json').write_text(json.dumps(result,indent=2))
for r in result:
    if ', 0]' in r['channel'] or '"S"' in r['channel'] and ', 2]' in r['channel']:
        print(json.dumps({**r,'entries':r['entries'][:2]}))
for index in [1,19,20,37]:
    r=result[index];e=r['entries'][0];L=int(re.search(r', (\d+)\]$',r['channel'])[1]);d=e['delta'];target=e['ratios'][0]
    candidates=[]
    for k in range(2,61):
        for full in [False,True]:
            step=1 if full else 2
            poles=[1-L-n for n in range(step,k+1,step)]+[1.5-n for n in range(1,k//2+1)]+[L+2-n for n in range(step,min(L,k)+1,step)]
            prod=math.prod(d-p for p in poles)
            if prod<=0:continue
            scale=math.sqrt(prod/(4*(3-2*math.sqrt(2)))**d)
            candidates.append((abs(scale/target-1),k,full,scale))
    print('PREF',index,sorted(candidates)[:1])
    _,k,full,_=min(candidates)
    step=1 if full else 2
    poles=[1-L-n for n in range(step,k+1,step)]+[1.5-n for n in range(1,k//2+1)]+[L+2-n for n in range(step,min(L,k)+1,step)]
    errs=[]
    for e in r['entries']:
        d=e['delta'];scale=math.sqrt(math.prod(d-p for p in poles)/(4*(3-2*math.sqrt(2)))**d)
        errs.extend(abs(scale*a/b-1) for a,b in zip(e['raw'],e['parsed']) if b)
    print('ALL ENTRIES CHECK',index,len(r['entries']),max(errs))
