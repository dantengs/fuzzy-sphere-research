"""Cluster only. Arguments: reviewed comparator source path and its SHA256."""
import hashlib, importlib.util, json, math, sys, tempfile
from pathlib import Path
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")
src, digest = sys.argv[1:]
assert hashlib.sha256(Path(src).read_bytes()).hexdigest() == digest.lower()
spec = importlib.util.spec_from_file_location("candidate", src)
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)

# Independent explicit omission, without the producer's block-sum formula.
i = np.arange(512)
z = (4 + i % 5) / 8
n = z * (1 + (i // 16) % 7)
for sl, size in [(slice(None),32), (slice(None),16), (slice(256),32), (slice(256,None),32)]:
    a, b = z[sl], n[sl]
    w = c.jackknife(a, b, size)
    t = b.sum()/a.sum()
    r = [np.delete(b, j).sum()/np.delete(a, j).sum()
         for j in np.split(np.arange(len(a)), len(a)//size)]
    np.testing.assert_allclose([w['energy'], w['se'], w['bias'], w['max_delete']],
        [t, math.sqrt(len(r)-1)*np.std(r), (len(r)-1)*(np.mean(r)-t), max(abs(r-t))])
assert c.ess(np.ones(512))['value'] == 0
assert c.screen(0., 0.)['passed'] and not c.screen(1., 0.)['passed']
assert not c.trial_statistics(np.ones((512,6)))['passed']
assert not c.screen(1., 0.125, 0.25)['passed']
assert c.screen(0.75, 0.125, 0.25)['passed']

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    ref = root/'ed'/'0.5'/'reference.csv'
    ref.parent.mkdir(parents=True)
    # Invented energies and binary-exact absolute uncertainties.
    base = (f"meta,{c.ED_PIN},{c.CONTRACT},1.11.7,2.0.1,0.5,5,5,3.160,9.5,2.0,absolute_total,D,sum_Di_over_sqrt5,half_beta\n"
            "assembly,2,0,0,0\nglobal,1,252,1,0,8,0,0,0.125,0.5,0.25,0.75,supported\n"
            "odd,3,2,1,0,8,0,0,0.25,0.5,0.25,0.75,supported\ngap,2,0.375\n"
            "finite,0.5,0.25,1,2,0,1,5,0,3,")
    good = "0.25,0.5,0.75\ncomplete\n"
    for bad in ["0.25,0.5\ncomplete\n", "nan,0.5,0.75\ncomplete\n",
                "0.25,0.5,1\ncomplete\n", good+"failure,finite,synthetic\n"]:
        ref.write_text(base+bad)
        try:
            c.ed_reference(ref, '0.5')
        except ValueError:
            continue
        raise AssertionError("invalid ED input accepted")
    ref.write_text(base+good)
    ed = c.ed_reference(ref, '0.5')
    assert ed['finite']['gap']['uncertainty'] == 0.75
    assert ed['asymptotic']['gap']['uncertainty'] == 0.375

    # Deliberately absent MC rows. The requested warm stage must stay blocked.
    def flags(names):
        return dict.fromkeys(names.split(), True)
    pins = dict(mc_pin=c.MC_PIN, ed_pin=c.ED_PIN)
    pilot = dict(**pins, ed_beta='0.5', **flags(
        'authorized mc_locked ed_locked mc_clean_exit ed_clean_exit no_warnings inputs_verified'))
    doc = dict(schema='onegap-precheck-v1', contract=c.CONTRACT, **pins,
        **flags('source_reviews_passed comparator_review_passed inputs_locked epyc9755_confirmed'),
        mc_check=flags('clean_exit all_tests_run no_skips no_warnings passed'),
        ed_check=flags('clean_exit no_warnings assembly_passed trials_passed passed'),
        stages={'pilot':pilot})
    att = root/'synthetic.json'
    att.write_text(json.dumps(doc))
    out = root/'report'
    sys.argv = [src, '--through','warm','--inputs',tmp,'--precheck',str(att),'--out',str(out)]
    assert c.main() != 0
    status = json.loads((out/'status.json').read_text())
    assert status['precheck_passed'] and status['next_permission'] is None
    assert status['stages']['pilot'] == 'FAIL'
    assert status['stages']['warm'] == 'BLOCKED_PREREQUISITE'
    assert status['stages']['middle'] == 'NOT_YET_AUTHORIZED'
    pilot = json.loads((out/'comparison.json').read_text())['stages']['pilot']
    assert pilot['rows']['gap']['projection']['allowance'] == 2.125
print("Synthetic checks passed")
