"""Fixed-field independent mpmath spot check; never modifies the chain.

Use a pinned candidate bundle and run on a compute node. Outputs are empirical
comparisons, not error bounds, and do not certify equilibration or convergence.
"""
import argparse
import gc
from hashlib import sha256
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
import traceback

import numpy as np
from frontend import archive, config
from frontend.analysis import _load
from frontend.quadrature import lll_quadrature


class Interrupted(Exception):
    pass


def stop(signum, _frame):
    raise Interrupted('signal '+str(signum))


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def write(path, data):
    archive.write_json(path,data)


def verify_bundle(path, pin, reference):
    raw=path.read_bytes()
    if sha256(raw).hexdigest()!=pin:
        raise ValueError('bundle manifest SHA mismatch')
    spec=json.loads(raw)
    expected=spec['reference_files']
    present={str(p.relative_to(reference)).replace('\\','/') for p in reference.rglob('*.py')}
    if present!=set(expected):raise ValueError('reference file set differs from manifest')
    for name,h in expected.items():
        if digest(reference/name)!=h:raise ValueError('reference file hash mismatch: '+name)
    if digest(__file__)!=spec['spot_check_sha256']:raise ValueError('spot-check script hash mismatch')
    return spec


def check_launch(source, meta, info):
    root=source.parent
    attempt=info['attempt']
    log=json.loads((source/'logs'/(attempt+'.json')).read_text())
    manifest=json.loads((root.parent/'campaign.json').read_text())
    point=manifest['points'][root.name]
    cid=info['chain_id']
    if cid not in point['chains'] or meta['config']!=dict(point['cfg'],chain_id=cid):raise ValueError('plan mismatch')
    if any(info[k]!=manifest[k] for k in ('binary_sha256','blas_sha256')):raise ValueError('binary/BLAS differs')
    if (log['status']!='COMPLETE' or log['exit_code']!=0 or log['attempt_id']!=attempt or
        log['snapshot']!=manifest['release_sha256'] or log['config_sha256']!=point['config_sha256'] or
        any(log[k]!=info[k] for k in ('run_id','binary_sha256','blas_sha256')) or
        int(log['slurm']['ARRAY_TASK_ID'])!=cid):raise ValueError('generation launch not successful')
    job=log['slurm']['JOB_ID']
    if not job.isdigit():raise ValueError('invalid job')
    import re
    exits=re.findall(r'(?m)^exit=([0-9]+)(?:\s|$)',(root/'audit'/(job+'.log')).read_text())
    if exits!=['0']:raise ValueError('Slurm job exit not verified')
    return log,manifest


def serial_matrix(mat, mp):
    return [[[mp.nstr(mp.re(mat[i,j]),85),mp.nstr(mp.im(mat[i,j]),85)]
             for j in range(mat.cols)] for i in range(mat.rows)]


def serial_result(result,mp):
    return {k:(mp.nstr(v,85) if k=='log_weight' else serial_matrix(v,mp)) for k,v in result.items()}


def compare(a,b,mp):
    """Componentwise absolute and scaled differences for mpmath versus numeric/string arrays."""
    x=mp.mpf('0'); y=mp.mpf('0'); loc=None
    for i in range(len(a)):
        for j in range(len(a[i])):
            v=mp.mpc(*a[i][j]); raw=b[i][j]
            w=mp.mpc(*raw) if isinstance(raw,list) else mp.mpc(complex(raw))
            e=abs(v-w);scale=max(mp.mpf(1),abs(v),abs(w))
            if e>x:x=e
            if e/scale>y:y=e/scale;loc=[i,j]
    return dict(max_abs=mp.nstr(x,12),max_scaled=mp.nstr(y,12),max_scaled_index=loc)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('source','release','blas','reference','manifest','out'):
        p.add_argument('--'+key,type=Path,required=True)
    p.add_argument('--bundle-sha256',required=True)
    p.add_argument('--campaign-sha256')
    p.add_argument('--fixture-input-sha256')
    p.add_argument('--spot-build',type=Path,required=True)
    p.add_argument('--spot-build-sha256',required=True)
    p.add_argument('--pair',action='append',type=int,required=True)
    p.add_argument('--budget-seconds',type=int,default=162000)
    p.add_argument('--allow-small-validation',action='store_true',help='small deterministic harness only')
    p.add_argument('--fixture-delay-seconds',type=int,default=0,help='inject delay for small-fixture timeout test only')
    a=p.parse_args()
    if len(a.pair)!=2 or len(set(a.pair))!=2:raise ValueError('exactly two distinct pair indices required')
    if a.budget_seconds<1:raise ValueError('invalid budget')
    if a.fixture_delay_seconds<0 or (a.fixture_delay_seconds and not a.allow_small_validation):
        raise ValueError('fixture delay is restricted to small validation')
    source=a.source.resolve(strict=True);release=a.release.resolve(strict=True);blas=a.blas.resolve(strict=True)
    reference=a.reference.resolve(strict=True);manifest=a.manifest.resolve(strict=True)
    out=a.out.resolve()
    if out.exists() or source in out.parents or release in out.parents:raise ValueError('choose new external output directory')
    out.mkdir(parents=True)
    status={'status':'RUNNING','stage':'start','started_unix':time.time(),
            'scope':'selected field and endpoints only; empirical; no thermalization or long-product certificate'}
    def update(stage,**details):
        status.update(stage=stage,updated_unix=time.time(),**details);write(out/'status.json',status)
    update('start')
    signal.signal(signal.SIGTERM,stop);signal.signal(signal.SIGINT,stop);signal.signal(signal.SIGALRM,stop)
    signal.alarm(a.budget_seconds)
    try:
        bundle=verify_bundle(manifest,a.bundle_sha256,reference)
        meta,info,_,_= _load(source)
        cfg=meta['config']
        if a.allow_small_validation:
            if (cfg['n']!=3 or cfg['g']!=1 or cfg['slices']>8 or
                    not a.fixture_input_sha256 or info['input_sha256']!=a.fixture_input_sha256):
                raise ValueError('small validation requires pinned N3 g1 fixture with <=8 slices')
            launch=json.loads((source/'logs'/(info['attempt']+'.json')).read_text())
            if (launch['status']!='COMPLETE' or launch['exit_code']!=0 or
                    any(launch[k]!=info[k] for k in ('run_id','binary_sha256','blas_sha256'))):
                raise ValueError('fixture launch not successful')
        else:
            if cfg['n']!=24 or cfg['g']!=3:raise ValueError('expected N24 g3')
            if not a.campaign_sha256 or digest(source.parent.parent/'campaign.json')!=a.campaign_sha256:
                raise ValueError('campaign SHA mismatch')
            check_launch(source,meta,info)
        if any(i<0 or i>=len(cfg['pairs']) for i in a.pair):raise ValueError('pair index out of range')
        freeze_hash=digest(release/'freeze.sha256')
        registered=(launch['snapshot'] if a.allow_small_validation else
                    json.loads((source.parent.parent/'campaign.json').read_text())['release_sha256'])
        if freeze_hash!=registered:
            raise ValueError('release SHA mismatch')
        lines=(release/'freeze.sha256').read_text().splitlines()
        for path in (release/'build/dqcp_cpu_fields',blas):
            target=str(path) if path==blas else str(path.relative_to(release))
            if lines.count(digest(path)+'  '+target)!=1:raise ValueError('tool not pinned: '+str(path))
        if digest(blas)!=info['blas_sha256']:raise ValueError('wrong BLAS')
        spot_build=a.spot_build.resolve(strict=True)
        build_file=spot_build/'build_manifest.json'
        if digest(build_file)!=a.spot_build_sha256:raise ValueError('spot build manifest SHA mismatch')
        build=json.loads(build_file.read_text())
        spot=spot_build/'spot_matrices'
        if (build['release_sha256']!=freeze_hash or build['spot_source_sha256']!=bundle['spot_source_sha256'] or
                build['spot_binary_sha256']!=digest(spot) or build['arch']!='znver3'):
            raise ValueError('spot build does not match frozen backend or candidate source')
        update('source_verified',chain_id=info['chain_id'],checkpoint_sha256=info['checkpoint_sha256'],
               input_sha256=info['input_sha256'],release_sha256=freeze_hash,n=cfg['n'],g=cfg['g'],
               dt=cfg['dt'],slices=cfg['slices'],small_validation=a.allow_small_validation,
               pairs=[cfg['pairs'][i] for i in a.pair])
        if a.fixture_delay_seconds:
            update('fixture_injected_delay',seconds=a.fixture_delay_seconds)
            time.sleep(a.fixture_delay_seconds)
        current,data=archive.generation(source)
        if current['sha256']!=info['checkpoint_sha256']:
            raise ValueError('source generation changed after verification')
        if not np.isfinite(data['condition']).all():raise ValueError('nonfinite overlap condition')
        index=int(np.argmax(data['condition']));sweep=cfg['warmup']+(index+1)*cfg['measure_every']
        update('replay_started',measurement=index,sweep=sweep,condition=float(data['condition'][index]))
        subprocess.run([sys.executable,'-B','-m','validation.replay',str(source),
                        str(release/'build/dqcp_cpu_fields'),str(out/'replay'),'--top-k','1','--retain'],check=True)
        replay=json.loads((out/'replay/replay.json').read_text())
        if not replay['measurement_digests_verified']:raise ValueError('missing measurement field digests')
        if replay['receipt']['sha256']!=info['checkpoint_sha256']:
            raise ValueError('replayed a different generation')
        entry=next(r for r in replay['selected'] if r['measurement']==index)
        field=np.load(out/'replay'/f'field-{index}.npy',allow_pickle=False)
        if sha256(field.tobytes()).hexdigest()!=entry['sha256']:raise ValueError('field digest mismatch')
        arrays=archive.read(source/'input.bin')
        jump=np.array([data['collective_accept'][sweep-1]],dtype='u1')
        fixed=out/'fixed.bin';archive.atomic(fixed,archive.pack(dict(arrays,fields=field,collective_accept=jump)))
        update('cpp_spot_started',field_sha256=entry['sha256'],fixed_sha256=digest(fixed))
        subprocess.run([str(spot),str(fixed),str(out/'spot'),str(blas),'--matrices'],check=True)
        r,observed=archive.generation(out/'spot')
        if r['input_sha256']!=digest(fixed) or r['binary_sha256']!=digest(spot) or r['blas_sha256']!=digest(blas):
            raise ValueError('unbound spot output')
        replay_check={}
        for key in ('energy','m2','weight'):
            x=complex(observed[key][0]);y=complex(data[key][index])
            replay_check[key]=dict(max_abs=abs(x-y),max_scaled=abs(x-y)/max(1,abs(x),abs(y)))
        for key in ('spin','spin_one','singlet_one','singlet_two'):
            if key not in data:continue
            x=np.asarray(observed[key]);y=np.asarray(data[key][index])
            delta=np.abs(x-y);replay_check[key]=dict(max_abs=float(delta.max()),
                      max_scaled=float((delta/np.maximum(1,np.maximum(abs(x),abs(y)))).max()))
        # Compare the saved static coefficients to the separately constructed binary64 table.
        q=lll_quadrature(cfg['n'])
        static_check={k:float(np.max(abs(q[k]-arrays[k]))) for k in ('u_hat','rho')}
        write(out/'cpp_replay_check.json',dict(observed_automatically_promoted=bool(observed['dd'][0]),
              replay_check=replay_check,independent_binary64_quadrature_max_abs=static_check))
        if max(v['max_scaled'] for v in replay_check.values())>1e-8:
            raise ValueError('fixed field disagrees with archived measurement')
        if max(static_check.values())>1e-10:raise ValueError('quadrature convention mismatch')
        sys.path.insert(0,str(reference.parent))
        from dqcp_v2.high_precision import mpmath_layers_from_fields,_eval_mpmath
        from dqcp_v2.propagator import QuadratureStrang2
        from dqcp_v2.model import trial_frames
        import mpmath as mp
        update('mp_environment',python=sys.version,numpy=np.__version__,mpmath=mp.__version__,
               reference_path=str(reference),bundle_sha256=a.bundle_sha256)
        prop=QuadratureStrang2(cfg['n'],cfg['g'],cfg['dt'],backend='numpy')
        trial=trial_frames(cfg['n'])[0]
        update('independent_layer_preflight_started')
        layer_mp=mpmath_layers_from_fields(field[:1],prop,dps=50)[0]
        layer_np=prop.layer(field[:1])[0]
        with mp.workdps(70):
            layer_difference=compare(serial_matrix(layer_mp,mp),layer_np,mp)
        write(out/'independent_layer_preflight.json',dict(slice_index=0,
              comparison=layer_difference,scope='NumPy reference vs mpmath; not a direct C++ layer comparison'))
        if float(layer_difference['max_scaled'])>1e-10:raise ValueError('independent layer convention mismatch')
        del layer_mp,layer_np
        results={}
        for precision in (50,70):
            update('mp_layers_started',precision=precision)
            layers=mpmath_layers_from_fields(field,prop,dps=precision)
            update('mp_transport_started',precision=precision)
            results[str(precision)]=[]
            for pair_index in a.pair:
                x,y=cfg['pairs'][pair_index]
                z=_eval_mpmath(layers,trial,x,y,precision)
                results[str(precision)].append(serial_result(z,mp))
                update('mp_endpoint_completed',precision=precision,pair_index=pair_index)
            write(out/f'mpmath_{precision}.json',dict(pairs=a.pair,results=results[str(precision)]))
            del layers;gc.collect()
        comparison={}
        with mp.workdps(90):
            for j,pair_index in enumerate(a.pair):
                r50=results['50'][j];r70=results['70'][j]
                block=observed['greens'][pair_index]
                mapping={'density_t2':0,'density_t1':1,'G_t2_t1':2,'H_t1_t2':3}
                output={}
                for key,idx in mapping.items():
                    output[key]=dict(reference_50_vs_70=compare(r70[key],r50[key],mp),
                                     cpp_vs_reference_70=compare(r70[key],block[idx],mp))
                reference_log=mp.mpf(r70['log_weight'])
                production_log=mp.mpf(float(observed['target'][0]))+mp.log(mp.mpf(float(observed['weight'][0])))
                output['log_weight']=dict(reference_50_vs_70=mp.nstr(abs(reference_log-mp.mpf(r50['log_weight'])),12),
                                          cpp_vs_reference_70=mp.nstr(abs(reference_log-production_log),12))
                comparison[str(pair_index)]=output
        write(out/'comparison.json',dict(comparison=comparison,pairs=[cfg['pairs'][i] for i in a.pair],
          scope='independent mpmath direct transport; analytic quadrature versus production binary64 static coefficients',
          limitations=['one sampled field and two pairs','no mathematical error bound',
             'does not independently verify Wick observables or equilibration',
             'precision difference is not a proof of correctness']))
        update('completed',status='COMPLETED_EMPIRICAL',finished_unix=time.time())
    except BaseException as e:
        previous_stage=status['stage']
        update('interrupted' if isinstance(e,(Interrupted,KeyboardInterrupt)) else 'failed',
               status='INTERRUPTED' if isinstance(e,(Interrupted,KeyboardInterrupt)) else 'FAILED',
               interrupted_during=previous_stage,error=repr(e),traceback=traceback.format_exc(),finished_unix=time.time())
        raise
    finally:
        signal.alarm(0)

if __name__=='__main__':main()
