"""Deterministic manufactured cases, no file or reference inputs."""
import json
import sys
from pathlib import Path

import numpy as np

from moments import RULES, _singlet, _precision, extract, extract_mc, review


def curves(poles, mixing):
    t = np.arange(12)
    c = np.zeros((12, 3, 3))
    c[:, 1:, 1:] = (mixing * np.asarray(poles)[None, None, :]**t[:, None, None]) @ mixing.T
    return c


def sample_se(x):
    return np.sqrt((len(x)-1)/len(x)*np.sum((x-np.mean(x))**2))


def tests():
    checks = []

    def check(label, ok):
        if not ok:
            raise AssertionError(label)
        checks.append(label)

    dt = 0.08
    t = np.arange(12)
    z = np.array([[1., .4], [.2, 1.2]])
    p, r, q = 5/8, 1/4, 4/5
    c = curves((p, r), z)
    j = q**t
    reference = -np.log([p, q])/dt
    result = extract(c, j)
    check("two_poles_and_exact_J", all(result[k]["accepted"] for k in ("S","J","ratio")))
    check("normalization", np.allclose([result[k]["gap"] for k in ("S", "J")], reference,
                                       rtol=1e-10, atol=1e-11))
    check("ratio", abs(result["ratio"]["ratio"]-2*reference[0]/reference[1]) < 1e-9)
    v = np.array(result["S"]["anchor"]["direction"])
    check("anchor_roots_and_norm", np.allclose(result["S"]["anchor"]["roots"], [r, p])
          and abs(np.linalg.norm(v)-1) < 1e-12)
    for label, d in (("early", 1), ("main", 2), ("late", 3)):
        w = result["S"]["windows"][label]
        check("one_operator_"+label, np.array_equal(w["direction"], v)
              and np.isclose(w["projected"][1]/w["projected"][0], p**d, rtol=1e-11))
        check("annihilates_fast_"+label, abs(np.array(w["direction"]) @ z[:, 1]) < 1e-11)

    distorted = c.copy()
    distorted[:, 0, :] = 91
    distorted[:, :, 0] = -9
    distorted[:, 1, 2] += .03
    distorted[:, 2, 1] -= .03
    distorted[7:] = -100
    check("basis_antisymmetry_and_support",
          abs(_singlet(distorted)["candidate_gap"]-reference[0]) < 1e-11)
    transform = np.array([[.1, 2.], [-3., -.1]])
    check("congruence_invariance",
          abs(_singlet(curves((p, r), transform @ z))["candidate_gap"]-reference[0]) < 1e-11)
    third = _singlet(curves((p, r, 1/8), np.column_stack((z, [1.5, .8]))))
    levels = [third["windows"][k]["gap"] for k in ("early", "main", "late")]
    check("positive_third_pole_monotonic_upper", levels[0] > levels[1] > levels[2] > reference[0])
    check("rank_failure", bool(_singlet(curves((p,), np.array([[1.], [0.]])))["reasons"]))
    check("coincident_roots", "anchor_unresolved_roots" in _singlet(curves((p, p), z))["reasons"])
    check("growth", "anchor_nondecaying_leading_root" in _singlet(curves((1.2, r), z))["reasons"])
    tail = c.copy()
    tail[2:7, 1, 1] += np.arange(5)*1e-4
    changed = _singlet(tail)
    direct = [sum(a*(v @ tail[d+k, 1:, 1:] @ v) for k, a in enumerate([12,6,4,3]))/25
              for d in range(4)]
    check("future_changes_moments_never_direction", np.array_equal(changed["anchor"]["direction"], v)
          and np.allclose(changed["projected_main"], direct, rtol=1e-12)
          and abs(changed["candidate_gap"]+np.log(direct[2]/direct[0])/.16) < 1e-11
          and abs(changed["candidate_gap"]-reference[0]) > 1e-6)
    tail[3:7, 1:, 1:] *= -1
    check("no_clipping", "late_invalid_moment_decay" in _singlet(tail)["reasons"])

    n = RULES["chains"]
    phase = 2*np.pi*np.arange(n)/n
    ps = p*np.exp(2e-4*np.cos(phase))
    qs = q*np.exp(2e-4*np.sin(phase))
    mixture = np.repeat(z[None], n, axis=0)
    mixture[:, 0, 0] += 3e-4*np.sin(phase)
    mixture[:, 0, 1] += 1e-3*np.cos(phase)
    cc = np.array([curves((x, r), a) for x, a in zip(ps, mixture)])
    jj = (1+3e-4*np.cos(phase[:, None])) * qs[:, None]**t
    mc = extract_mc(c, j, cc, jj)
    check("synthetic_statistical_accept", all(mc[k]["accepted"] for k in ("S","J","ratio")))
    check("all_deletions", [x["source_row"] for x in mc["deletions"]] == list(range(1, n+1)))
    check("independent_jackknife_S",
          np.isclose(mc["S"]["mc"]["gap_se"], sample_se(-np.log(ps)/dt), rtol=1e-8, atol=1e-12))
    check("independent_jackknife_ratio",
          np.isclose(mc["ratio"]["mc"]["ratio_se"], sample_se(2*np.log(ps)/np.log(qs)), rtol=1e-6, atol=1e-10))
    check("two_signal_directions", len(review(mc)["S"]["snr"]) == 12)
    vs = np.array([d["S"]["anchor"]["direction"] for d in mc["deletions"]])
    expected = np.column_stack([mixture[:, 1, 1], -mixture[:, 0, 1]])
    expected /= np.linalg.norm(expected, axis=1)[:, None]
    check("reestimated_each_deletion", np.max(np.abs(vs-expected)) < 1e-11
          and np.max(np.abs(vs-v)) > 1e-4)
    for name, indices, weights in (("C0", [0], [1]), ("M3", range(3, 7), [12,6,4,3])):
        matrices = np.average(cc[:, indices, 1:, 1:], axis=1, weights=weights)
        for mode, vectors in (("fixed", np.tile(v, (n,1))), ("recomputed", expected)):
            se = sample_se([u @ m @ u for u, m in zip(vectors, matrices)])
            check(name+"_"+mode+"_uncertainty", np.isclose(
                mc["S"]["mc"]["signal"][name+"_"+mode]["se"], se, rtol=1e-8, atol=1e-12))
    weak = extract_mc(c, j, cc*(1+.2*np.sin(phase))[:,None,None,None], jj)
    check("weak_moment_rejected", not weak["S"]["accepted"] and not weak["ratio"]["accepted"]
          and "M3_recomputed_weak_signal" in weak["S"]["reasons"])
    for field in ("gap","ratio"):
        probe = dict(reasons=[], relative_drift={"early":.06}, **{"candidate_"+field:1.})
        replicas = [dict(reasons=[], relative_drift={"early":.06+.005*np.sin(a)},
                         **{"candidate_"+field:1+.001*np.sin(a)}) for a in phase]
        _precision(probe, replicas, field)
        check(field+"_paired_drift_limit", probe["reasons"] == ["early_paired_drift"])
    cc[17, 0, 1:, 1:] = 0.
    bad = extract_mc(c, j, cc, jj)
    check("invalid_deletion_preserved", len(bad["deletions"]) == n and
          all(bad[k]["mc"]["invalid_loo"] == [17] and not bad[k]["accepted"] for k in ("S", "ratio")))
    check("no_subset_se", bad["S"]["mc"]["gap_se"] is None and bad["ratio"]["mc"]["ratio_se"] is None)
    json.dumps([result, mc, bad, review(mc), review(bad)], allow_nan=False)
    checks.append("strict_json")
    return dict(synthetic=True, passed=True, checks=checks)


if __name__ == "__main__":
    with Path(sys.argv[1]).open("x") as f:
        json.dump(tests(), f, allow_nan=False, indent=2)
