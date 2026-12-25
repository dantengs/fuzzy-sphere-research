import ast, hashlib, json, math, pathlib, re

ROOT=pathlib.Path('D:/WorkSpace/mathematica/cftboot_cluster/SO5_DQCP')
OUT=pathlib.Path(__file__).parent

def parse_file(p):
    raw=p.read_text(encoding='utf-8-sig')
    rows=[]
    for m in re.finditer(r'Channel\[(.*?)\]\s*->\s*',raw,re.S):
        i=m.end(); depth=0
        for j in range(i,len(raw)):
            if raw[j]=='{': depth+=1
            if raw[j]=='}':
                depth-=1
                if depth==0: break
        s=raw[i:j+1].replace('\\\n','').replace('\\\r\n','')
        s=re.sub(r'`[\d.]*','',s).replace('*^','e').replace('{','[').replace('}',']')
        data=ast.literal_eval(s)
        rows.append({'channel':' '.join(m.group(1).split()),'line':raw.count('\n',0,m.start())+1,'roots':data})
    return rows

records=[]
for L in [23,27,31]:
    folder=ROOT/'v_singlet/Gst/3d'/f'Proj_SO5_3d_L{L}_Ev_Sst_GSstDsDt_Gst44_nvg_ConstrBFGS_minS'/'EFM'
    for p in folder.glob('Spectrum_*.m'):
        rec={'side':'old','cutoff':L,'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'external':[float(x) for x in p.stem.split('_')[1:4]]}
        rows=parse_file(p)
        for key,chan,target in [('J','op[op, v[1, 1], 1, -1], 1',2),('T','op[op, v[0, 0], 1, 1], 2',3)]:
            hits=[(r,d,b) for r in rows if r['channel']==chan for d,b in r['roots'] if abs(d-target)<1e-6]
            rec[key]=[{'dimension':d,'raw':b,'line':r['line']} for r,d,b in hits]
            if len(hits)==1:
                b=hits[0][2][0]
                mapped=b/(math.sqrt(5)*(10**.25 if key=='J' else 1))
                f=b/math.sqrt(20 if key=='J' else 5)
                rec[key][0].update(new_convention=mapped,f_fixed=f,ward_ratio=(10/b**2 if key=='J' else 1.5*rec['external'][0]**2/b**2))
        records.append(rec)

folder=ROOT/'vst_mixing/Proj_SO5_3d_L23_Evst_Gvst344_Gt32_Gother3_OPE_skydive_minS_ver4/EFM'
for p in folder.glob('Spectrum_*.m'):
    rec={'side':'new','cutoff':23,'path':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'external':[float(x) for x in p.stem.split('_')[1:4]]}
    rows=parse_file(p)
    for key,chan,target in [('J','op[op, "A", 1, -1], 1',2),('T','op[op, "S", 1, 1], 2',3)]:
        hits=[(r,d,b) for r in rows if r['channel']==chan for d,b in r['roots'] if abs(d-target)<1e-6]
        rec[key]=[{'dimension':d,'raw':b,'line':r['line']} for r,d,b in hits]
        if len(hits)==1:
            b=hits[0][2][0]
            rec[key][0].update(new_convention=b,f_fixed=(b/((2/5)**.25*math.sqrt(2)) if key=='J' else b),ward_ratio=((2/5)**.5/b**2 if key=='J' else .3*rec['external'][0]**2/b**2))
    if len(rec['T'])==1:
        b=rec['T'][0]['raw']; d=rec['external']
        K=sum(x*y for x,y in zip(b,d))/sum(x*x for x in d)
        residual=[x-K*y for x,y in zip(b,d)]
        rec['T'][0]['ward_vector']={'expected_direction':d,'coefficient_over_delta':[x/y for x,y in zip(b,d)],'least_squares_scale':K,'projected':[K*y for y in d],'relative_residual':math.sqrt(sum(x*x for x in residual)/sum(x*x for x in b)),'componentwise_CT_over_O5':[.3*(y/x)**2 for x,y in zip(b,d)]}
    records.append(rec)
OUT.joinpath('raw_extraction.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
for r in records:
    print(r['side'],r['cutoff'],pathlib.Path(r['path']).name)
    print(json.dumps({k:r[k] for k in ['external','J','T']},indent=2))
