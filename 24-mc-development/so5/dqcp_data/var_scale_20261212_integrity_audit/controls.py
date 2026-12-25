"""Recheck native arrays and isolate a falsified-reference negative control in a throwaway copy."""
from pathlib import Path
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import numpy as np

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent
D = BASE/'var_scale_20261212'
M = BASE/(D.name+'_methods')
ED = BASE.parent/'results/so5_ed_audit_20261212/ed.json'
KEYS = ('dJ','dT','phi_perp','tensor_T')

def read(p):
    return json.loads(p.read_text(encoding='utf8'))

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def native():
    fields = []
    streams = []
    rows = {}
    for n,num in [(8,384),(12,768)]:
        with np.load(D/f'base{n}.npz', allow_pickle=False) as raw, np.load(D/f'new{n}.npz', allow_pickle=False) as new:
            assert np.array_equal(new['id'], np.arange(num))
            for k in raw.files:
                assert np.array_equal(raw[k],new[k]), k
            assert new['field_sha256'].shape == (num,360,32)
            fields.append(new['field_sha256'].reshape(-1,32).copy().view('V32').ravel())
            streams.extend(new['streams'])
            diffs = {}
            for k in KEYS:
                c = raw['native_'+k]
                assert np.unique(c.reshape(-1,c.shape[-1]),axis=0).shape[0]==num*3
                diffs[k]=float(np.max(abs(new[k][...,0,0]-c)/np.maximum(1,abs(c))))
            assert max(diffs.values()) < 1e-9
            item=dict(chains=num,measurements=num*360,shared_equal_arrays=len(raw.files),max_normalized_00_difference=diffs)
            if n==12:
                delta=abs(new['w2']-new['probe_w2'])
                ref=new['fsum_w2']
                err=np.maximum(abs(new['w2']-ref),abs(new['probe_w2']-ref))/ref
                assert np.all(err<64*np.finfo(float).eps)
                item.update(w2_changes=int(np.count_nonzero(delta)),w2_max_abs=float(delta.max()),w2_max_rel_to_fsum=float(err.max()))
            rows[n]=item
    flat=np.concatenate(fields)
    assert len(np.unique(flat))==len(flat)==414720
    assert len(set(streams))==len(streams)==1152
    return dict(by_size=rows,unique_streams=len(streams),unique_field_hashes=len(flat))

def reference_control():
    # Run the original, unedited comparison script twice in an isolated temporary project.
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        copy=Path(tmp)
        W=copy/'dqcp_data'/M.name
        ref=copy/'results'/ED.parent.name/ED.name
        ref.parent.mkdir(parents=True)
        frozen=read(M/'fits.sha256.json')
        for k in [*frozen,M.name+'/compare.py',M.name+'/fits.sha256.json']:
            f=copy/'dqcp_data'/k
            f.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(BASE/k,f)
        def run():
            env=dict(os.environ,MPLCONFIGDIR=str(copy/'mpl'),PYTHONUTF8='1')
            subprocess.run([sys.executable,'-X','utf8','-B','compare.py'],cwd=W,env=env,check=True,capture_output=True)
            with (W/'all_methods.csv').open(encoding='utf-8-sig',newline='') as f:
                return list(csv.DictReader(f))
        shutil.copyfile(ED,ref)
        original=run()
        assert sha(W/'all_methods.csv')==sha(M/'all_methods.csv')
        obj=read(ref)
        for n in ('8','12'):
            for k in KEYS:
                obj['values'][n][k]+=0.875
        ref.write_text(json.dumps(obj),encoding='utf8')
        test=run()
        assert len(original)==len(test)==176
        changes={k:sum(a[k]!=b[k] for a,b in zip(original,test)) for k in original[0]}
        for a,b in zip(original,test):
            np.testing.assert_allclose(float(b['ED'])-float(a['ED']),.875)
            if a['z_vs_ED']:
                np.testing.assert_allclose(float(b['z_vs_ED'])-float(a['z_vs_ED']),-.875/float(a['SE']))
        assert {k for k in changes if changes[k]}=={'ED','z_vs_ED'}
        return dict(csv_original_sha256=sha(M/'all_methods.csv'),perturbation=.875,changed_cells_per_column=changes)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    answer={'local_inputs':native(),'negative_control':reference_control()}
    (ROOT/'controls.json').write_text(json.dumps(answer,indent=2,allow_nan=False),encoding='utf8')
    print(answer)
