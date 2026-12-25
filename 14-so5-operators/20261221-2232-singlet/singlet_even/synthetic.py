"""Deterministic algebra tests. No physical curves or random draws."""
from pathlib import Path
import json
import sys
import numpy as np
from .analysis import prepare, predict, exact, validate_family, family_size, shapes, modes


def tests():
    checks = {}

    def check(name, ok):
        checks[name] = bool(ok)

    t = np.arange(12)
    root = np.linalg.cholesky((np.eye(3)+np.ones((3,3)))/2)
    def series(q, mixing=root, middle=.79):
        c = np.zeros((12,4,4))
        c[:,1:,1:] = (mixing * np.asarray([.51,middle,q])**t[:,None,None]) @ mixing.T
        c[:,0,:] = -23.
        c[:,:,0] = 37.
        return c

    c = series(.92)
    j = .8**t
    first = exact(7,c,j)
    a = first["S"]["anchor"]
    check("full_metric_condition", abs(a["condition"]-4) < 1e-12)
    check("top_root_separation", abs(a["relative_separation"]-(.92-.79)/.92) < 1e-12)
    check("three_active_directions", len(a["direction"]) == 3 and
          abs(first["S"]["gap"]+np.log(.92)/.08)<1e-11 and first["ratio"]["accepted"])
    c[:,:1,:] = c[:,:,:1] = 0
    check("contact_excluded", exact(8,c,j)==first)
    singular = c.copy()
    singular[0,1:,1:] = np.ones((3,3))
    negative = c.copy()
    negative[2:7,1:,1:] *= -20
    for label, x, tag in (("singular",singular,"anchor_"),
                          ("repeated_leading_root",series(.92,middle=.92),"anchor_unresolved_roots"),
                          ("negative",negative,"invalid_moment_decay")):
        r = exact(7,x,j)
        check(label, not r["S"]["accepted"] and not r["ratio"]["accepted"] and
              any(tag in cause for cause in r["S"]["reasons"]))

    phase = 2*np.pi*np.arange(64)/64
    qs = .92*np.exp(.0001*np.cos(phase))
    qj = .8*np.exp(.0001*np.sin(phase))
    u = np.repeat(root[None],64,axis=0)
    u[:,2,2] *= 1+.0003*np.cos(phase)
    u[:,2,0] += .0002*np.sin(phase)
    cc = np.array([series(q,m) for q,m in zip(qs,u)])
    jj = (1+.0003*np.cos(phase[:,None])) * qj[:,None]**t
    combined = {k:np.zeros((65,)+shape,complex) for k,shape in shapes(7).items()}
    combined.update(conn=np.concatenate((c[None],cc))+3j, j=np.concatenate((j[None],jj))-4j)
    check("family", validate_family(7,combined)==family_size(8)==986 and family_size(5)==602
          and family_size(7,current=False,energy=False)==960 and modes(7)==modes(8)==(0,2,4,6))
    features = prepare(7,combined,relatives=[0,2,4,6])
    result = predict(7,features)
    check("accepted", all(result[k]["accepted"] for k in ("S","J","ratio")))
    check("deletions", [x["source_row"] for x in result["deletions"]]==list(range(1,65)))
    check("two_signal_modes", len(result["S"]["mc"]["signal"]) == 12)
    expected = np.linalg.solve(u.transpose(0,2,1),np.tile([0.,0.,1.],(64,1))[...,None])[...,0]
    expected /= np.linalg.norm(expected,axis=1)[:,None]
    directions = np.array([x["S"]["anchor"]["direction"] for x in result["deletions"]])
    check("directions_recomputed", np.max(abs(expected-directions))<1e-11 and np.ptp(directions[:,0])>1e-6)
    for channel,field,y in (("S","gap",-np.log(qs)/.08), ("ratio","ratio",2*np.log(qs)/np.log(qj))):
        se = np.sqrt(63/64*np.sum((y-y.mean())**2))
        check(channel+"_se", np.isclose(result[channel]["mc"][field+"_se"],se,rtol=1e-6,atol=1e-10))

    features["loo_c"][17,0,1:,1:] = 0.
    fail = predict(7,features)
    check("one_bad_deletion", len(fail["deletions"])==64 and fail["J"]==result["J"] and
          all(fail[k]["mc"]["invalid_loo"]==[17] and not fail[k]["accepted"] for k in ("S","ratio")))
    check("no_subset_recovery", fail["S"]["mc"]["gap_se"] is None and
          fail["ratio"]["mc"]["ratio_se"] is None and fail["S"]["gap"] is None)
    try:
        prepare(7,combined,relatives=[0,4,2,6])
    except ValueError:
        checks["reject_wrong_order"] = True
    else:
        checks["reject_wrong_order"] = False
    try:
        predict(7,dict(features, loo_j=jj[:-1]))
    except ValueError:
        checks["reject_missing_row"] = True
    else:
        checks["reject_missing_row"] = False
    json.dumps([result,fail],allow_nan=False)
    return dict(synthetic=True, passed=all(checks.values()), checks=checks)


if __name__=="__main__":
    with Path(sys.argv[1]).open("x") as f:
        json.dump(tests(),f,indent=2)
