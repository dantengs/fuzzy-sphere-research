"""Replay extracted audit tools with an explicit read-only source-project root.

The audit bundle is a companion to the original project, not a replacement for
the large original datasets or Git objects. No SSH is used by this entry point.
All outputs are beside the extracted tools. Configuration changes paths only.
"""
import argparse, importlib.util, json, sys, tarfile, unittest, subprocess
from pathlib import Path

HERE=Path(__file__).resolve().parents[1]

def runtime_plan(data_python,science_python):
    if not data_python or not science_python:raise ValueError('Both runtime paths required')
    return [('root',str(data_python)),('kk',str(data_python)),('ope',str(science_python))]

def required_summary(summary,expected):
    for key,value in expected.items():
        if key not in summary or summary[key]!=value:raise RuntimeError('Required numerical gate failed: '+key)

def safe_members(names):
    allowed={f'N{n}.{ext}' for n in range(5,11) for ext in ('bin','toml')}
    normalized=[x.removeprefix('./') for x in names]
    if len(normalized)!=12 or set(normalized)!=allowed:raise ValueError('Invalid primitive archive inventory')
    return normalized

class ReplayTests(unittest.TestCase):
    def test_expected(self):self.assertEqual(len(safe_members([f'N{n}.{e}' for n in range(5,11) for e in ('bin','toml')])),12)
    def test_bad_name(self):
        with self.assertRaises(ValueError):safe_members(['../outside'])
    def test_missing(self):
        with self.assertRaises(ValueError):safe_members([])
    def test_split_runtime(self):self.assertEqual(runtime_plan('data.exe','science.exe'),[('root','data.exe'),('kk','data.exe'),('ope','science.exe')])
    def test_missing_runtime(self):
        with self.assertRaises(ValueError):runtime_plan('', 'science.exe')
    def test_unittest_count_api(self):
        suite=unittest.defaultTestLoader.loadTestsFromTestCase(ReplayTests)
        self.assertGreaterEqual(suite.countTestCases(),6)
    def test_summary_pass(self):required_summary({'anomalies':0,'ok':True},{'anomalies':0,'ok':True})
    def test_summary_anomaly_rejected(self):
        with self.assertRaises(RuntimeError):required_summary({'anomalies':1},{'anomalies':0})
    def test_missing_summary_rejected(self):
        with self.assertRaises(RuntimeError):required_summary({}, {'ok':True})

def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m;spec.loader.exec_module(m);return m

def suite_or_halt(cls):
    r=unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.loadTestsFromTestCase(cls))
    if not r.wasSuccessful():raise RuntimeError('Required replay tests failed')
    return r.testsRun

def root_replay(project):
    m=module('replay_root',HERE/'tools/root_audit.py')
    m.PROJECT=project;m.PACKAGE=project/'analysis/Nle10_stable_release_20261019';m.RESULT=m.PACKAGE/'results/kk_update_20261019'
    count=suite_or_halt(m.AuditTests)
    m.dump(HERE/'tests/root_tests.json',{'tests_run':count,
        'failures':0,'errors':0,'success':True,'tool_sha256':m.sha(m.__file__)})
    m.process_provenance();m.process_supplementary();m.process_fits();m.process_archives();m.process_historical_fits();m.process_old_names()

def kk_replay(project):
    p=HERE/'kk';sys.path.insert(0,str(p));m=module('independent_kk_audit',p/'independent_kk_audit.py')
    m.RELEASE=project/'analysis/Nle10_stable_release_20261019';m.KKROOT=m.RELEASE/'inputs/kk_diagnostics'
    m.SPECTRUM=m.RELEASE/'results/kk_update_20261019/spectrum';m.OLD=m.RELEASE/'results/kk_update_20261019/kk_candidates'
    m.run_tests();m.audit()
    required_summary(json.loads((p/'inventory_summary.json').read_text(encoding='utf-8')),{'arithmetic_anomalies':0})
    out=p/'primitive_export';out.mkdir(exist_ok=True)
    with tarfile.open(p/'primitive_export.tar.gz') as archive:
        members=[x for x in archive.getmembers() if x.isfile()];safe_members([x.name for x in members])
        for x in members:archive.extract(x,out,filter='data')
    q=module('check_primitives',p/'check_primitives.py');q.tests();q.audit(out)
    required_summary(json.loads((p/'primitive_reconstruction_summary.json').read_text(encoding='utf-8')),{'discrepancy_count':0})
    s=module('summarize_science',p/'summarize_science.py');s.tests();s.build()

def ope_replay(project):
    p=HERE/'ope';sys.path.insert(0,str(p));analysis=project/'analysis'
    oracle=module('oracle',p/'oracle.py');oracle.fixture_suite()
    g=module('audit_geometry',p/'audit_geometry.py');g.RELEASE=analysis/'Nle10_stable_release_20261019';g.OLD=analysis/'xy_ope_final_20261017/review_norm'
    result={'spin_factors':{str(l):g.spin_factor(l) for l in range(9)},'SO5_lower':g.lower_cg(),'PH_Fock':g.fock_ph(),'stress':g.stress(),'representation_boundary':g.rep_boundary()}
    result['all_passed']=all(result[x]['all_passed'] for x in ['SO5_lower','PH_Fock','stress','representation_boundary'])
    if not result['all_passed']:raise RuntimeError('Replayed geometry failed')
    (p/'geometry_checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    a=module('audit_primitives',p/'audit_primitives.py');a.ANALYSIS=analysis;a.RELEASE=analysis/'Nle10_stable_release_20261019'
    a.OLD=analysis/'xy_ope_final_20261017';a.FULL11=analysis/'xy_missing_submit_20261017/report_20261017_2141/fullQ/N11';a.main()
    required_summary(json.loads((p/'primitive_summary.json').read_text(encoding='utf-8')),{'calibration_all_passed':True})
    c=module('audit_component_signs',p/'audit_component_signs.py');c.ROOT=a.RELEASE/'results/kk_update_20261019/ope';c.main()
    j=module('join_legacy_affected',p/'join_legacy_affected.py');j.OLD=a.OLD/'tables';j.main()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--mode',choices=['test','root','kk','ope','all'],default='test')
    ap.add_argument('--source-project',type=Path)
    ap.add_argument('--data-python',default=sys.executable,help='Python with numpy and pandas')
    ap.add_argument('--science-python',default=sys.executable,help='Python with numpy and scipy')
    args=ap.parse_args();suite_or_halt(ReplayTests)
    if args.mode=='test':return
    if args.source_project is None:raise ValueError('Explicit source-project path required')
    project=args.source_project.resolve()
    if not (project/'analysis/Nle10_stable_release_20261019').is_dir():raise ValueError('Missing frozen source package')
    if args.mode=='all':
        plan=runtime_plan(args.data_python,args.science_python)
        # Both dependency checks run before processing any real inputs.
        for exe,imports in [(args.data_python,'import numpy,pandas'),(args.science_python,'import numpy,scipy')]:
            subprocess.run([exe,'-c',imports],check=True)
        for mode,exe in plan:
            subprocess.run([exe,__file__,'--mode',mode,'--source-project',str(project)],check=True)
    elif args.mode=='root':root_replay(project)
    elif args.mode=='kk':kk_replay(project)
    elif args.mode=='ope':ope_replay(project)
    print(json.dumps({'mode':args.mode,'status':'PASS','source_project':str(project),'output':str(HERE)}))

if __name__=='__main__':main()
