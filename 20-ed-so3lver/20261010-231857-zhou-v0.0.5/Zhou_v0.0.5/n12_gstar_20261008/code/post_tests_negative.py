"""Negative gates on copies/receipts only; original tuned spectra remain immutable."""
import copy,csv,hashlib,importlib.util,json,os,shutil,tomllib,uuid
from pathlib import Path
H=Path(__file__).resolve().parent
def load(name,file):
    spec=importlib.util.spec_from_file_location(name,H/file);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
summary=load('summary_check','tuned_final_summary.py')
verify=load('algebra_check','tuned_verify_postprocess.py')
halfdir=H/'half_tests/N6_measured_v2';hp=halfdir/'paper_phi_phi_J.toml'
half=tomllib.loads(hp.read_text(encoding='utf-8'))
post=H/'post_tests/N6_final_v2_post';current=H/'post_tests/N6_final_v2_current';profile=H/'post_tests/profile_n6_final.toml'
norm=tomllib.loads((post/'normalization.toml').read_text(encoding='utf-8'))
out=H/'post_tests'/'negative_receipts'/uuid.uuid4().hex;out.mkdir(parents=True)
results=[]
def rejected(name,call):
    try:call()
    except (AssertionError,verify.VerificationError,ValueError) as e:
        results.append(dict(case=name,status='rejected',reason=str(e)));return
    raise AssertionError('False acceptance: '+name)
summary.verify_half(hp,half,norm,6,.95)
for key,value in (('f_phi_phi_J',half['f_phi_phi_J']+.1),('f_phi_phi_T',half['f_phi_phi_T']+.1),
                  ('package_sha256','5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b'),
                  ('runner_sha256','0'*64),('old_eigenstates_imported',True),('g',.9753477137817606)):
    d=copy.deepcopy(half);d[key]=value
    rejected('half_'+key,lambda d=d:summary.verify_half(hp,d,norm,6,.95))
n=copy.deepcopy(norm);n['density_normalization']*=1.01
rejected('literal_normalization',lambda:summary.verify_half(hp,half,n,6,.95))
with hp.with_suffix('.csv').open(encoding='utf-8',newline='') as f:
    reader=csv.DictReader(f);header=reader.fieldnames;row=next(reader)
for name,key,value in (('signed_rank1','amp_J_to_phi_rank1_m0',str(-float(row['amp_J_to_phi_rank1_m0']))),
                       ('new_L0_payload_binding','L0_payload_sha256','0'*64)):
    folder=out/name;folder.mkdir();r=copy.deepcopy(row);r[key]=value
    csvfile=folder/'paper_phi_phi_J.csv'
    with csvfile.open('w',encoding='utf-8',newline='') as f:w=csv.DictWriter(f,header);w.writeheader();w.writerow(r)
    for ell in (0,1):
        dest=folder/'blocks'/f'L{ell}'/'eig.ckpt';dest.mkdir(parents=True)
        for filename in ('payload.jls','sha256.txt'):os.link(halfdir/'blocks'/f'L{ell}'/'eig.ckpt'/filename,dest/filename)
    d=copy.deepcopy(half);d['csv_sha256']=summary.sha(csvfile)
    rejected(name,lambda folder=folder,d=d:summary.verify_half(folder/'paper_phi_phi_J.toml',d,norm,6,.95))
for name in ('wrong_source_count','wrong_K2','nonfinite_C2'):
    clone=out/name;shutil.copytree(post,clone)
    if name=='wrong_source_count':
        f=clone/'source_views.toml';text=f.read_text(encoding='utf-8');assert 'source_count = 40' in text
        f.write_text(text.replace('source_count = 40','source_count = 41',1),encoding='utf-8')
    elif name=='wrong_K2':
        f=next((clone/'exports').glob('projection_L0_C2_*/K2.csv'))
        with f.open(encoding='utf-8',newline='') as stream:rd=csv.DictReader(stream);head=rd.fieldnames;rs=list(rd)
        rs[0]['real']=str(float(rs[0]['real'])+.01)
        with f.open('w',encoding='utf-8',newline='') as stream:wr=csv.DictWriter(stream,head);wr.writeheader();wr.writerows(rs)
    else:
        f=clone/'exports/kk_L0_L1/source_states.csv'
        with f.open(encoding='utf-8',newline='') as stream:rd=csv.DictReader(stream);head=rd.fieldnames;rs=list(rd)
        rs[0]['C2']='inf'
        with f.open('w',encoding='utf-8',newline='') as stream:wr=csv.DictWriter(stream,head);wr.writeheader();wr.writerows(rs)
    rejected(name,lambda clone=clone:verify.Verifier(clone,profile).run(current,True))
badprofile=out/'old_g_profile.toml'
badprofile.write_text(profile.read_text(encoding='utf-8').replace('g = 0.95','g = 0.9753477137817606'),encoding='utf-8')
rejected('old_g_profile',lambda:verify.Verifier(post,badprofile).run(current,True))
report=dict(status='PASS',negative_cases=len(results),cases=results,
            scope='Copied export corruption and receipt mutations; no original eigenstate payload modified')
(H/'post_tests/negative_tests.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(report,indent=2))
