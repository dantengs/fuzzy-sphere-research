"""Deterministic manufactured cases, no file or reference inputs."""
import json
import sys
from pathlib import Path

import numpy as np

from moments import RULES, _singlet, extract, extract_mc, review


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
    for label, d in (("early", 1), ("main", 2), ("late", 3)):
        w = result["S"]["windows"][label]
        check("roots_"+label, np.allclose(w["roots"], [r**d, p**d], rtol=1e-10, atol=1e-12))
        check("annihilates_fast_"+label, abs(np.array(w["direction"]) @ z[:, 1]) < 1e-11)

    distorted = c.copy()
    distorted[:, 0, :] = 91
    distorted[:, :, 0] = -9
    distorted[:, 1, 2] += .03
    distorted[:, 2, 1] -= .03
    distorted[0] = distorted[8:] = -100
    check("basis_antisymmetry_and_support",
          abs(_singlet(distorted)["candidate_gap"]-reference[0]) < 1e-11)
    transform = np.array([[.1, 2.], [-3., -.1]])
    check("congruence_invariance",
          abs(_singlet(curves((p, r), transform @ z))["candidate_gap"]-reference[0]) < 1e-11)
    third = _singlet(curves((p, r, 1/8), np.column_stack((z, [1.5, .8]))))
    levels = [third["windows"][k]["gap"] for k in ("early", "main", "late")]
    check("positive_third_pole_monotonic_upper", levels[0] > levels[1] > levels[2] > reference[0])
    check("rank_failure", bool(_singlet(curves((p,), np.array([[1.], [0.]])))["reasons"]))
    check("coincident_roots", "main_unresolved_roots" in _singlet(curves((p, p), z))["reasons"])
    check("growth", "main_nondecaying_leading_root" in _singlet(curves((1.2, r), z))["reasons"])

    n = RULES["chains"]
    phase = 2*np.pi*np.arange(n)/n
    ps = p*np.exp(2e-4*np.cos(phase))
    qs = q*np.exp(2e-4*np.sin(phase))
    cc = np.array([curves((x, r), z) for x in ps])
    jj = (1+3e-4*np.cos(phase[:, None])) * qs[:, None]**t
    mc = extract_mc(c, j, cc, jj)
    check("synthetic_statistical_accept", all(mc[k]["accepted"] for k in ("S","J","ratio")))
    check("all_deletions", [x["source_row"] for x in mc["deletions"]] == list(range(1, n+1)))
    check("independent_jackknife_S",
          np.isclose(mc["S"]["mc"]["gap_se"], sample_se(-np.log(ps)/dt), rtol=1e-8, atol=1e-12))
    check("independent_jackknife_ratio",
          np.isclose(mc["ratio"]["mc"]["ratio_se"], sample_se(2*np.log(ps)/np.log(qs)), rtol=1e-6, atol=1e-10))
    check("two_signal_directions", len(review(mc)["S"]["snr"]) == 12)
    cc[17, :, 1:, 1:] = 0.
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
