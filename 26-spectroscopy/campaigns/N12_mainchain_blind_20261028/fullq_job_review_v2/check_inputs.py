from pathlib import Path
import argparse,csv,hashlib,re,json
EXPECTED_RUN='/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N12'
EXPECTED_PARITY='420729297e3d0720b54df8cb09069ddcc00843d8e89bc71bcde7ce4980182478'
EXPECTED_CONFIG='ae8089edcd561099c882e6cf0ca4f80edea38fc9283fdbc29f076b62783e9f0b'
EXPECTED_SUMMARY='8ce56e5166ae8335389ad4dde5d3e67352f14fadb36aa40e50d8cea3c559fba0'
def check(run,config,parity,summary):
    assert run.rstrip('/')==EXPECTED_RUN,'input run must be 3889, never shadow'
    for path,want in [(config,EXPECTED_CONFIG),(parity,EXPECTED_PARITY),(summary,EXPECTED_SUMMARY)]:
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==want,'input SHA mismatch: '+str(path)
    text=Path(summary).read_text(encoding='utf-8')
    hit=re.search(r'^run\s*=\s*"([^"]+)"',text,re.M)
    assert hit and hit.group(1).rstrip('/')==EXPECTED_RUN,'parity summary is not for 3889'
    expected={(0,b,l) for b in (0,1,2) for l in range(4)}
    actual=set();keys=set();count=0;total=0
    with Path(parity).open(encoding='utf-8',newline='') as f:
        for row in csv.DictReader(f):
            total+=1
            if abs(float(row['threshold'])-.25)>1e-12:continue
            a,b,l=[int(round(float(row[k]))) for k in ('sA','sB','L')]
            assert all(abs(float(row[k])-v)<1e-12 for k,v in [('sA',a),('sB',b),('L',l)]),'noninteger sector in parity_kk'
            key=(a,b,l,int(round(float(row['C2']))),int(round(float(row['mode']))))
            assert key not in keys,'duplicate parity mode'
            keys.add(key);actual.add((a,b,l));count+=1
    assert actual==expected,'12/12 coverage failed: missing='+str(sorted(expected-actual))+' extra='+str(sorted(actual-expected))
    assert total==411 and count==109,'unexpected parity mode count'
    result={'run':run,'coverage':'12/12','parity_job':3675,'all_threshold_parity_rows':total,'threshold025_modes':count,'reuse_parity':True}
    print(json.dumps(result));return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--run',required=True);p.add_argument('--config',required=True);p.add_argument('--parity',required=True);p.add_argument('--summary',required=True)
    a=p.parse_args();check(a.run,a.config,a.parity,a.summary)
