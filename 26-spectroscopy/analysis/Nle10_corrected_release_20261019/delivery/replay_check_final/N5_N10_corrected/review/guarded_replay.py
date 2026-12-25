"""Run the extracted package while refusing data reads from old workspaces."""
import argparse,json,os,runpy,sys,unittest
from pathlib import Path

def inside(path,root):
    p=os.path.normcase(os.path.abspath(os.fspath(path)));r=os.path.normcase(os.path.abspath(os.fspath(root)))
    return p==r or p.startswith(r+os.sep)
def blocked(path,workspace,package):return inside(path,workspace) and not inside(path,package)

class GuardTests(unittest.TestCase):
    def test_package_allowed(self):self.assertFalse(blocked('workspace/package/inputs/a','workspace','workspace/package'))
    def test_old_data_rejected(self):self.assertTrue(blocked('workspace/old/a','workspace','workspace/package'))
    def test_similar_prefix_not_package(self):self.assertTrue(blocked('workspace/package_old/a','workspace','workspace/package'))
    def test_runtime_allowed(self):self.assertFalse(blocked('runtime/lib/a','workspace','workspace/package'))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--package',type=Path);ap.add_argument('--workspace',type=Path);ap.add_argument('--test',action='store_true');a=ap.parse_args()
    r=unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.loadTestsFromTestCase(GuardTests))
    if not r.wasSuccessful():raise RuntimeError('Replay filesystem guard tests failed')
    if a.test:return
    if a.package is None or a.workspace is None:raise ValueError('Explicit package and workspace required')
    package=a.package.resolve();workspace=a.workspace.resolve();out=package/'results/recomputed';violations=[]
    def audit(event,args):
        if event not in ('open','os.listdir','os.scandir') or not args:return
        p=args[0]
        if not isinstance(p,(str,bytes,os.PathLike)):return
        if isinstance(p,bytes):p=os.fsdecode(p)
        if blocked(p,workspace,package):
            violations.append(str(p));raise PermissionError('Replay attempted old-workspace data access: '+str(p))
    sys.addaudithook(audit)
    os.chdir(package);sys.path.insert(0,str(package));sys.argv=[str(package/'run_analysis.py'),'--out',str(out)]
    runpy.run_path(str(package/'run_analysis.py'),run_name='__main__')
    if violations:raise RuntimeError('Old workspace dependency observed')
    result={'status':'PASS','old_workspace_file_access_blocked':True,'observed_violations':0,
        'package_root':str(package),'guarded_events':['open','os.listdir','os.scandir'],
        'scope':'Original workspace data refused; installed runtimes and temporary fixture directories remain available.'}
    (out/'guarded_replay_verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False))

if __name__=='__main__':main()
