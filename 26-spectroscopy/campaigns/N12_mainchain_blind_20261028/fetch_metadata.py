from pathlib import Path
import subprocess,tarfile,hashlib,json,shlex
ROOT=Path(__file__).resolve().parent
SSH=r'C:\Windows\System32\OpenSSH\ssh.exe'
BASE='/nfs/work/researcher/Tcc_v0.0.1_20261011/results'
FILES=[*(f'parity_20261013/N12/{f}' for f in ('parity.csv','parity_kk.csv','parity_summary.toml','ope3_phiphi_spin_parity.csv')),
       *(f'ope3_20261012/N12/{f}' for f in ('ope3_input.toml','ope3_named.csv','ope3_phiphi_spin.csv','ope3_spin2_singlet_insertion.csv','ope3_three_point.csv','ope3.toml')),
       *(f'supp_v0116_20261012/N12/{f}' for f in ('coverage_run.toml','coverage.toml','manifest.toml','physics_report.toml'))]

def run():
    downloads=ROOT/'downloads';downloads.mkdir(exist_ok=True)
    archive=downloads/'metadata_mainchain.tar'
    if archive.exists():raise ValueError('refuse overwrite')
    command='tar -cf - -C '+shlex.quote(BASE)+' '+' '.join(map(shlex.quote,FILES))
    with archive.open('wb') as out,(downloads/'metadata.stderr').open('wb') as err:
        subprocess.run([SSH,'-o','BatchMode=yes','-o','ConnectTimeout=20','ResearchCluster',command],stdin=subprocess.DEVNULL,stdout=out,stderr=err,check=True,timeout=90)
    target=ROOT/'cluster_records'
    with tarfile.open(archive,'r:') as tf:
        members=tf.getmembers()
        assert {m.name for m in members}==set(FILES)
        for m in members:
            assert m.isfile() and '..' not in Path(m.name).parts and not Path(m.name).is_absolute()
            path=target/m.name;path.parent.mkdir(parents=True,exist_ok=True)
            assert not path.exists();path.write_bytes(tf.extractfile(m).read())
    cmd='cd '+shlex.quote(BASE)+' && sha256sum '+' '.join(map(shlex.quote,FILES))
    digest_path=downloads/'metadata_remote_sha256.txt'
    with digest_path.open('wb') as out,(downloads/'metadata_hash.stderr').open('wb') as err:
        subprocess.run([SSH,'-o','BatchMode=yes','-o','ConnectTimeout=20','ResearchCluster',cmd],stdin=subprocess.DEVNULL,stdout=out,stderr=err,check=True,timeout=90)
    records={}
    for line in digest_path.read_text(encoding='utf-8').splitlines():
        digest,name=line.split(None,1);name=name.lstrip('* ')
        actual=hashlib.sha256((target/name).read_bytes()).hexdigest();assert actual==digest
        records[name]=actual
    assert len(records)==len(FILES)
    (ROOT/'metadata_receipt.json').write_text(json.dumps({'base':BASE,'sha256':records,'cluster_writes':False},indent=2),encoding='utf-8')
    print('Downloaded and verified',len(records),'small metadata files')

if __name__=='__main__':run()
