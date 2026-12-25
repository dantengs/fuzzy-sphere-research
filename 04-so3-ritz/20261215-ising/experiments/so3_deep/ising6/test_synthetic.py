"""Run at repository root with python -I -B. Fabricated diagonal inputs only."""
from pathlib import Path
import sys, types
import numpy as np
here=Path("experiments/so3_deep/ising6").resolve()
sys.path[:0]=[str(here),str(here.parent/'ising5')]
if sys.platform=="win32":
    sys.modules["resource"]=types.ModuleType("resource")  # Linux counters are unused
import sample, all_score
assert Path(sample.__file__).parent==here
from verify_all import verify_all
trial,mc,ed={}, {}, {}
widths=[[3,2,3,2,2,1,1],[4,2,4,3,3,1,2]]
ed["dims_all"]=np.array([(l,x,w+1) for (l,x), w in zip(all_score.SECTORS,widths[1])])
for j,w in enumerate(widths[1]):
    e = np.arange(w+1)*.8+j*.4
    ed[f'E{j}']=e
    trial[f'mask{j}']=mc[f'mask{j}']=np.arange(widths[0][j])
    for d,row in enumerate(widths): trial[f'roots{d}_{j}']=e[:row[j]]
    for op,mat in zip('GK',[np.eye(w), np.diag(e[:w])]):
        trial[op+str(j)] = mat
        mc[op+str(j)] = np.stack([mat]*128)
for i,j in sample.LINKS:
    for op in 'AV': mc[f'{op}{i}{j}']=np.zeros((128,widths[1][i],widths[1][j]))
def synthetic_obs(n,e,m):
    z=np.ones(47)
    z[[0,1,2,3,4,5,17,11]]=e[0][0],e[1][0],e[0][1],e[2][0],e[3][0],e[4][0],e[2][1],e[3][0]-e[1][0]
    return z,{}
sample.observables=synthetic_obs
sample.infer(0,mc)
report=dict(widths=widths,max_abs={},max_over_tolerance={},trial=mc['value'][0].reshape(2,-1),ref=mc["value"][0,:47])
verify_all(report,mc,ed,trial)
outputs={}
all_score.save=lambda k,v:outputs.setdefault(k,v)
summary=all_score.spectrum(0,mc,ed,trial,report)
assert summary["match"]==summary["covered"]==sum(map(sum,widths))
assert all(r["strict"] for r in outputs["levels"] if r['covered'])
assert all("g_match" not in r for r in outputs["levels"] if r['ell']==0 and r['X']==1 and r['rank']==1)
assert any("g_mc_BA" not in r for r in outputs["levels"] if r['covered'])
for key in ("all_deleted0","all_value","all_cov","all_bias"):
    original = mc[key].flat[-1]
    mc[key].flat[-1] += .1
    try:
        verify_all(report,mc,ed,trial)
    except ArithmeticError:
        pass
    else:
        raise AssertionError("accepted tampered " + key)
    mc[key].flat[-1] = original
print("synthetic MC/reconstruction/post-lock tests passed")
