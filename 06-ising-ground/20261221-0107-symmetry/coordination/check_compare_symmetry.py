"""Synthetic only. Run with -B and the final compare_onegap.py path on epyc9755."""
import hashlib, importlib.util, json, math, sys, tempfile
from pathlib import Path
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")
src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("compare_symmetry.py")
digest = "addebf52c28f387744bf14a2d9b5b0bd59bc4323749f18e17098f8f660776aba"
assert hashlib.sha256(src.read_bytes()).hexdigest() == digest
spec = importlib.util.spec_from_file_location("candidate", src)
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)

# Explicit deletion rather than subtracting block means.
i = np.arange(512)
z = (4 + i % 5) / 8
n = z * (1 + (i // 16) % 7)
for sl, size in [(slice(None),32), (slice(None),16), (slice(256),32), (slice(256,None),32)]:
    a, b = z[sl], n[sl]
    w = c.jackknife(a, b, size)['energy']
    t = b.sum()/a.sum()
    r = np.array([np.delete(b,j).sum()/np.delete(a,j).sum()
                  for j in np.split(np.arange(len(a)), len(a)//size)])
    np.testing.assert_allclose([w['value'], w['se'], w['bias'], w['max_delete']],
        [t, math.sqrt(len(r)-1)*r.std(), (len(r)-1)*(r.mean()-t), max(abs(r-t))])
assert c.ess(np.ones(512))['value'] == 0
assert c.screen(0.,0.)['passed'] and not c.screen(1.,0.)['passed']
assert not c.trial_statistics(np.ones((512,6)))['passed']

def flags(names):
    return dict.fromkeys(names.split(), True)

pins = dict(mc_pin='c526b83da0b9eb3ebdb887d6f956f9a868fd5bcc',
            ed_pin='4b38d211788554bb598158ecfc089fcd439865bc')
doc = dict(schema='onegap-precheck-v1', contract=c.CONTRACT, **pins,
    ed_schema_sha256='8315dab005f543e5b20d9c14bc12eeca8f8c0703b8da192ef57ddb638b61ffd6', comparator_sha256=digest,
    **flags('source_reviews_passed comparator_review_passed inputs_locked epyc9755_confirmed'),
    mc_check=flags('clean_exit all_tests_run no_skips no_warnings passed'),
    ed_check=flags('clean_exit no_warnings assembly_passed trials_passed passed'), stages={})

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    att = root/'synthetic.json'
    stages = ('pilot','warm','middle','long','fine')
    for stream, (stage,key) in enumerate(zip(stages,('0.5','0.5','1','2','2')),1):
        beta = float(key)
        warm = 64 if stage == 'pilot' else 128
        doc['stages'][stage] = dict(**pins, stage=stage, stream=100+stream, ed_beta=key,
            beta=beta, dt=.0125 if stage=='fine' else .025, discard=warm, keep=512,
            **flags('authorized mc_locked ed_locked inputs_verified stage_metadata_verified '
                    'trial_metadata_verified mc_clean_exit ed_clean_exit no_warnings'))
        folder = root/'mc'/stage
        folder.mkdir(parents=True)
        for name, energy in [('even',1),('odd',9)]:
            with (folder/(name+'.jsonl')).open('w') as f:
                for t in range(-warm,512):
                    row = [t,.5]
                    if t >= 0:
                        phase = (-1,1,1,1)[t%4]
                        noise = (1,0,-1,0)[t%4]/8 + (-1)**(t//32)/64
                        row += [phase,0,energy*phase+noise,0,phase]
                    print(json.dumps(row), file=f)
        ref = root/'ed'/key/'reference.csv'
        ref.parent.mkdir(parents=True,exist_ok=True)
        csv = (f"meta,{c.ED_PIN},{c.CONTRACT},1.11.7,2.0.1,{key},5,5,3.160,9.5,2.0,absolute_total,D,sum_Di_over_sqrt5,half_beta\n"
               "assembly,2,0,0,0\nglobal,1,252,1,0,8,0,0,0.125,0.5,0.25,0.75,supported\n"
               "odd,9,2,1,0,8,0,0,0.25,0.5,0.25,0.75,supported\ngap,8,0.375\n"
               f"finite,{beta},{beta/2},1,1,0,1,9,0,8,0.25,0.5,0.75\ncomplete\n")
        ref.write_text(csv)

    def run(label, through, ok):
        out = root/label
        att.write_text(json.dumps(doc))
        sys.argv = [str(src),'--through',through,'--inputs',tmp,'--precheck',str(att),'--out',str(out)]
        code = c.main()
        status = json.loads((out/'status.json').read_text())
        assert status['precheck_passed'] and (code == 0) == ok, status
        return status, json.loads((out/'comparison.json').read_text())

    status, _ = run('prefix','pilot',True)
    assert status['next_permission']=='warm' and status['stages']['warm']=='NOT_YET_AUTHORIZED'
    status, table = run('full','fine',True)
    assert status['decision']=='FINAL_REPORT_ONLY' and status['next_permission'] is None
    fine, final = table['stages']['fine'], table['final']
    gap = fine['rows']['gap']
    assert gap['projection']['allowance']==1.125 and gap['finite_comparison']['allowance']==.75
    se = gap['mc']['se']
    assert math.isclose(final['conditional_lower'],8-4*se-1.125-4*math.hypot(se,se))
    assert final['conditional_status']=='CONDITIONALLY_RESOLVED_POSITIVE_MC_GAP'
    assert final['unconditional_status']=='INSUFFICIENT_SYSTEMATIC_CONTROL'
    assert final['finite_setting_status']==final['ed_status']=='POSITIVE'
    gap['projection']['delta'] = 8
    assert c.final_assessment(fine,True,doc['stages']['fine'])['conditional_status']=='INSUFFICIENT_PROJECTION'
    fine['trials']['odd']['passed'] = False
    assert c.final_assessment(fine,False,doc['stages']['fine'])['finite_setting_status']=='UNDEFINED_OR_INVALID_INPUT'

    for bad in ('0.25,0.5','nan,0.5,0.75','0.25,0.5,1'):
        ref.write_text(csv.replace('0.25,0.5,0.75\ncomplete',bad+'\ncomplete'))
        assert not c.read_reference(ref,'2',{})['valid']
    ref.write_text(csv.replace('supported','cluster_only').replace('complete','failure,support,synthetic'))
    doc['stages']['long']['ed_clean_exit'] = False
    status, table = run('failed','fine',False)
    assert ['odd','cluster_only'] in table['references']['2']['support_states']
    assert status['stages']['long']=='FAIL' and status['stages']['fine']=='BLOCKED_PREREQUISITE'
    assert status['next_permission'] is None
    (root/'mc'/'pilot'/'odd.jsonl').rename(root/'withheld')
    status, _ = run('missing','warm',False)
    assert status['stages']['pilot']=='FAIL' and status['stages']['warm']=='BLOCKED_PREREQUISITE'
    assert status['stages']['middle']=='NOT_YET_AUTHORIZED' and status['next_permission'] is None
print('Synthetic checks passed')
