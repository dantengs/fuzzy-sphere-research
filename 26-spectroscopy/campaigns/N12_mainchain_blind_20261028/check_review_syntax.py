"""Remote bash parser only: script bytes on stdin, no remote files/commands run."""
from pathlib import Path
import subprocess,json,hashlib
ROOT=Path(__file__).resolve().parent/'fullq_job_review_v2'
SSH=r'C:\Windows\System32\OpenSSH\ssh.exe'
FILES=['fullq_mainchain.sbatch','submit_fullq.sh','list_blocked_nodes.sh','check_node_is_clear.sh']
def run():
 result={}
 for name in FILES:
  p=ROOT/name
  with p.open('rb') as stdin,(ROOT/(name+'.syntax.stdout')).open('wb') as stdout,(ROOT/(name+'.syntax.stderr')).open('wb') as stderr:
   r=subprocess.run([SSH,'-o','BatchMode=yes','-o','ConnectTimeout=20','ResearchCluster',
       'env -u BASH_ENV bash --noprofile --norc -n'],stdin=stdin,stdout=stdout,stderr=stderr,timeout=60)
  assert r.returncode==0,(name,(ROOT/(name+'.syntax.stderr')).read_text(encoding='utf-8'))
  result[name]={'bash_syntax_pass':True,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
 (ROOT/'syntax_checks.json').write_text(json.dumps({'scripts':result,'remote_mode':'bash -n only; no script execution or file upload','cluster_writes':False},indent=2),encoding='utf-8')
 print('Bash syntax checks passed for',len(result),'scripts; no submission/upload')
if __name__=='__main__':run()
