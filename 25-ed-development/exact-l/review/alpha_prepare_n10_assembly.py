from pathlib import Path
import subprocess,json,hashlib,shlex
root=Path(__file__).resolve().parent.parent
repo=root/'alpha_0.1.0'
git=['git','-c',f'safe.directory={repo.as_posix()}','-C',str(repo)]
def run(args):return subprocess.check_output(args,text=True,encoding='utf-8').strip()
revision=run(git+['rev-parse','HEAD'])
paths=run(git+['diff','--name-only','eb777c2','HEAD','--','models','packages','experiments','cluster','Project.toml']).splitlines()
archive=root/'review'/'alpha_n10_assembly_delta.tar'
run(git+['archive','--format=tar','-o',str(archive),'HEAD',*paths])
dest='/nfs/work/researcher/alpha_0.1.0_memory/n10_assembly_optimized_20260921'
base='/nfs/work/researcher/alpha_0.1.0_memory/assembly_combined_n8_v2/code'
q=shlex.quote
run(['ssh','-o','BatchMode=yes','cluster-example',f'mkdir -p {q(dest+"/physics")} && cp -a {q(base)} {q(dest+"/code")}'])
run(['scp','-o','BatchMode=yes',str(archive),f'cluster-example:{dest}/delta.tar'])
run(['ssh','-o','BatchMode=yes','cluster-example',f'tar -xf {q(dest+"/delta.tar")} -C {q(dest+"/code")} && bash -n {q(dest+"/code/cluster/dqcp_n10_sector.sbatch")}'])
files=run(git+['ls-files','models','packages','experiments','cluster','Project.toml']).splitlines()
manifest={p:hashlib.sha256(subprocess.check_output(git+['show',f'HEAD:{p}']).replace(b'\r\n',b'\n')).hexdigest() for p in files}
record={'revision':revision,'remote':dest,'N':10,'V0':-.9437,'files':manifest,'changed_files':paths}
path=root/'review'/'alpha_n10_assembly_deployment.json';path.write_text(json.dumps(record,indent=2),encoding='utf-8')
run(['scp','-o','BatchMode=yes',str(path),f'cluster-example:{dest}/deployment.json'])
verify="import json,hashlib,pathlib; r=pathlib.Path("+repr(dest)+");d=json.loads((r/'deployment.json').read_text());bad=[p for p,h in d['files'].items() if hashlib.sha256((r/'code'/p).read_bytes().replace(b'\\r\\n',b'\\n')).hexdigest()!=h];print(json.dumps({'revision':d['revision'],'verified_files':len(d['files']),'mismatches':bad}));assert not bad"
print(run(['ssh','-o','BatchMode=yes','cluster-example','python3 -c '+q(verify)]))
print('Prepared only. No N10 job submitted.')
