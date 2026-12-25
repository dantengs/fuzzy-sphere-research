"""Independent corrected-release acceptance primitives. No production-code import."""
import csv, hashlib, json, math, unittest, argparse, tomllib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
HERE=Path(__file__).resolve().parent
TOL=1e-10

def near(a,b):
    if not (math.isfinite(a) and math.isfinite(b) and abs(a-b)<=TOL*max(1,abs(b))):raise AssertionError((a,b))

def read(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def ns(value):
    return tuple(int(n) for n in str(value).split(';') if n)

def assert_sizes(value):
    z=ns(value)
    if len(set(z))!=len(z) or any(n<5 or n>10 for n in z):raise AssertionError('invalid fit Ns')
    return z

def account(expected,rows,key='channel_key',status='status'):
    e=list(expected);ids=[r[key] for r in rows]
    if len(set(e))!=len(e) or len(ids)!=len(e) or set(ids)!=set(e) or len(set(ids))!=len(ids):raise AssertionError('channel accounting mismatch')
    if any(not r.get(status) for r in rows):raise AssertionError('missing channel disposition')

def linear(ns_,ys):
    x=[1/n for n in ns_];xm=sum(x)/len(x);ym=sum(ys)/len(ys)
    sxx=sum((a-xm)**2 for a in x);b=sum((a-xm)*(v-ym) for a,v in zip(x,ys))/sxx;a=ym-b*xm
    variance=sum((v-a-b*t)**2 for t,v in zip(x,ys))/(len(x)-2)
    return a,math.sqrt(variance*(1/len(x)+xm*xm/sxx))

def signed_reduce(me,z,cg,dim=14):
    if cg is None or z==0 or cg==0:raise ValueError('no signed normalization')
    return me/z/cg*math.sqrt(dim)

def route_difference(a,b,signed):
    return abs(a-b) if signed else abs(abs(a)-abs(b))

def window_error(main,alts,se):
    if len(alts)!=2 or any(a is None for a in alts):return None
    return math.hypot(se,max(abs(a-main) for a in alts))

def physical_intercept(v,signed,certified):
    return v if certified and (signed or v>=0) else None

class AcceptanceFixtures(unittest.TestCase):
    def test_accounting_all97(self):account([str(i) for i in range(97)],[dict(channel_key=str(i),status='diagnostic') for i in range(97)])
    def test_accounting_missing(self):
        with self.assertRaises(AssertionError):account(['a','b'],[dict(channel_key='a',status='ok')])
    def test_accounting_duplicate(self):
        with self.assertRaises(AssertionError):account(['a','b'],[dict(channel_key='a',status='ok'),dict(channel_key='a',status='ok')])
    def test_accounting_blank_status(self):
        with self.assertRaises(AssertionError):account(['a'],[dict(channel_key='a',status='')])
    def test_size_positive(self):self.assertEqual(assert_sizes('6;7;8;9;10'),(6,7,8,9,10))
    def test_size_n11_negative(self):
        with self.assertRaises(AssertionError):assert_sizes('6;7;8;9;10;11')
    def test_signed_negative_cg(self):near(signed_reduce(-2,1,-.5),signed_reduce(4,1,1))
    def test_missing_sign_not_assumed(self):
        with self.assertRaises(ValueError):signed_reduce(2,1,None)
    def test_signed_route_opposites(self):self.assertEqual(route_difference(-2,2,True),4);self.assertEqual(route_difference(-2,2,False),0)
    def test_magnitude_negative_fit_blank(self):self.assertIsNone(physical_intercept(-.1,False,True));self.assertEqual(physical_intercept(-.1,True,True),-.1)
    def test_uncertified_odd_blank(self):self.assertIsNone(physical_intercept(1,True,False))
    def test_missing_error_blank(self):self.assertIsNone(window_error(1,[1.1,None],.03))
    def test_error_same_units(self):near(window_error(1,[1.04,1.02],.03),.05);near(window_error(2,[2.08,2.04],.06),.10)
    def test_centered_regression(self):a,se=linear([6,7,8,9,10],[2+3/n for n in [6,7,8,9,10]]);near(a,2);near(se,0)

def fixture_suite():
    import io
    buf=io.StringIO();r=unittest.TextTestRunner(stream=buf,verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(AcceptanceFixtures))
    (HERE/'acceptance_fixture_log.txt').write_text(buf.getvalue(),encoding='utf8')
    (HERE/'acceptance_fixture_receipt.json').write_text(json.dumps(dict(tests=r.testsRun,failures=len(r.failures),errors=len(r.errors),passed=r.wasSuccessful(),source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2),encoding='utf8')
    print(buf.getvalue())
    if not r.wasSuccessful():raise SystemExit(1)

def baseline():
    fixture_suite()
    historical=read(ROOT/'audit_inputs/ope/legacy_620_affected_channels.csv')
    assert len(historical)==97 and len({r['channel_key'] for r in historical})==97
    n10=read(ROOT/'inputs/fullQ/N10/xy_blocks_raw.csv')
    cfg=tomllib.loads((ROOT/'inputs/physics/N10/ope3.toml').read_text(encoding='utf8-sig'.replace('utf8','utf-8')))
    # Analytic STF geometry independent of production CG implementation:
    # G=diag(-1,-1,-1,-1,4)/sqrt20; J=u*u^T (u.u=0,u*.u=1).
    # tr(G^3)=3/sqrt20; tr(J^dag G J)=-1/sqrt20; ||tr(Q_AQ_BQ_C)||²=189/10.
    norm=math.sqrt(189/10)
    signedcg={'s0_s0':math.sqrt(14)/norm*3/math.sqrt(20),'s1_s1':-math.sqrt(14)/norm/math.sqrt(20)}
    examples=[]
    for rowno in [345,1577]:
        r=n10[rowno-2]
        assert r['X_label']==r['Z_label']=='kk_C2_5_m1' and int(r['rank'])==0
        me=float(r['me_1'])+float(r['me_2']);cg=signedcg[r['sector']];v=signed_reduce(me,float(cfg['Z_T']),cg)
        examples.append(dict(csv_row=rowno,sector=r['sector'],me=me,Z_T=cfg['Z_T'],signed_CG=cg,lambda3j=v,lambda_trace=v/norm))
    near(examples[0]['lambda3j'],examples[1]['lambda3j'])
    sourcecounts={}
    for n in range(5,11):
        rows=read(ROOT/f'inputs/fullQ/N{n}/xy_blocks_raw.csv')
        assert all(int(r['N'])==n and float(r['source_discarded_weight'])==0 for r in rows)
        assert all(r['source_profile']=='full_saved_KK_Q_sources_no_tail_drop_v1' for r in rows)
        sourcecounts[n]=len(rows)
    out=dict(historical_channels=97,N10_TTT_independent=examples,fullQ_counts=sourcecounts,no_clipped_source_inputs=True,scope='independent baseline; outputs not inspected yet')
    (HERE/'independent_acceptance_baseline.json').write_text(json.dumps(out,indent=2),encoding='utf8');print(json.dumps(out,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['fixtures','baseline']);a=p.parse_args()
    fixture_suite() if a.mode=='fixtures' else baseline()
