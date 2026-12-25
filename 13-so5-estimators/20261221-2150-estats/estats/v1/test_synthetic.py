"""Deterministic, synthetic-only checks. Do not open a measurement archive."""
import json
import unittest
import numpy as np
from numpy.testing import assert_allclose
from audit import analyze, check_rows, load_route
from diagnostics import (MEANS, THIRDS, angles, autocorrelation, concentration,
                         extract_group, jackknife, paired, weights)


def manufacture():
    rng = np.random.default_rng(20261221)
    size = (64, 24, 12)
    def noise(dims):
        return rng.normal(size=dims) + 1j * rng.normal(size=dims)
    w = rng.uniform(.2, 1.8, size[:2])
    one = .2 + .4j + .1 * noise(size + (3,))
    late = .6 - .2j + .2 * noise(size + (3,))
    t = np.arange(12)
    basis = np.array([[1., .2], [.5, .9], [.3, -.4]])
    poles = np.array([.92, .68]) ** t[:, None]
    two = (late[..., :, None] * one[..., None, :]
           + np.einsum("ai,ti,bi->tab", basis, poles, basis) + .01 * noise(size + (3, 3)))
    j = .87 ** t + .02 * noise(size)
    trace = dict(weight=w, one=one, late=late, two=two, j=j)

    def segment(sl):
        wg = w[:, sl]
        rows = {}
        for key in MEANS:
            z = trace[key][:, sl]
            total = (z * wg.reshape(wg.shape + (1,) * (z.ndim - 2))).sum(axis=1)
            rows[key] = np.stack([total.sum(0)/wg.sum()] + [
                np.delete(total, r, 0).sum(0)/np.delete(wg, r, 0).sum() for r in range(64)])
        rows["disc"] = rows["late"][..., :, None] * rows["one"][..., None, :]
        rows["conn"] = rows["two"] - rows["disc"]
        return rows

    groups = {"all": segment(slice(None))}
    for i, name in enumerate(THIRDS):
        groups[name] = segment(slice(8*i, 8*i + 8))
    blocks = dict(weight=w.reshape(64, 3, 8).sum(2),
                  singlet_two=(two * w[..., None, None, None]).reshape(64, 3, 8, 12, 3, 3).sum(2))
    return trace, blocks, groups


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.route = load_route()
        cls.trace, cls.blocks, cls.groups = manufacture()
        cls.brief, cls.detail, cls.series = analyze(cls.route, cls.trace, cls.blocks, cls.groups, 8)

    def test_full_recomputation_and_pairing(self):
        for group, d in self.detail["groups"].items():
            result = d["extraction"]
            self.assertEqual(len(result["deletions"]), 64)
            for f in ("S", "J", "ratio"):
                key = "ratio" if f == "ratio" else "gap"
                assert_allclose(d["jackknife"][f + "_main"]["se"], result[f]["mc"][key + "_se"])
                for side in ("early", "late"):
                    assert_allclose(d["jackknife"][f + "_drift_" + side]["se"],
                                    result[f]["mc"]["relative_drift_se"][side])
            for name in ("S_main", "ratio_main", "J_main", "M3", "J_drift_late"):
                x = np.asarray(d["theta"][name])
                loo = x[1:]
                centered = loo - loo.mean()
                se = (63/64 * (centered**2).sum())**.5
                q = self.brief["groups"][group]["deletion"][name]
                assert_allclose(q["max_d2_share"], np.max(centered**2)/np.sum(centered**2))
                assert_allclose(q["max_shift_over_se"], np.max(abs(loo - x[0])) / se)
                assert_allclose(q["abs_bias_over_se"], 63*abs(loo.mean() - x[0])/se, atol=2e-9)
        for name, row in self.detail["paired_B3_B1"].items():
            a, b = [np.array(self.detail["groups"][g]["theta"][name]) for g in ("B1", "B3")]
            assert_allclose(row["se"], self.route.raw._se(b[1:] - a[1:]))
            assert_allclose(self.brief["paired_B3_B1"][name]["z"], (b[0]-a[0])/row["se"])

    def test_independent_fixed_direction_derivative(self):
        # Perturb one observation weight in the original complex, normalized statistic.
        tr = self.trace
        v = np.r_[0., self.detail["groups"]["all"]["extraction"]["S"]["anchor"]["direction"]]
        def perturbed(eps):
            w = tr["weight"].copy()
            w[11, 5] *= 1 + eps
            means = {k: np.tensordot(w/w.sum(), tr[k], axes=2) for k in MEANS}
            conn = means["two"] - np.einsum("ti,tj->tij", means["late"], means["one"])
            c = np.einsum("i,tij,j->t", v, conn.real, v)
            m = [np.average(c[i:i+4], weights=[12, 6, 4, 3]) for i in range(4)]
            vals = {f"C{i}": val for i, val in enumerate(c)}
            vals.update({f"M{i}": val for i, val in enumerate(m)})
            for i, name in enumerate(("early", "main", "late"), 1):
                vals["S_" + name] = -np.log(m[i]/m[0]) / (.08*i)
            vals.update({f"J{i}": means["j"][i].real for i in range(3, 12)})
            for i in range(5, 10):
                vals[f"Jbox{i}"] = sum(vals[f"J{j}"] for j in range(i - 2, i + 3))
            return vals
        eps = .01
        plus, minus = perturbed(eps), perturbed(-eps)
        self.assertEqual(set(plus), set(self.series))
        for key, h in self.series.items():
            assert_allclose(h[11, 5], tr["weight"].sum()*(plus[key]-minus[key])/(2*eps),
                            atol=2e-8, rtol=2e-6)
            assert_allclose(h.sum(), 0, atol=2e-9)

    def test_missing_and_zero(self):
        rows = np.arange(65, dtype=float).tolist()
        rows[32] = None
        self.assertFalse(jackknife(rows)[0]["available"])
        self.assertFalse(jackknife(rows[:-1])[0]["available"])
        self.assertFalse(jackknife([1.] + [.8]*64)[0]["available"])
        self.assertIsNone(paired({"x": rows}, {"x": rows})[0]["x"]["z"])
        a = angles([[1., 0.], [-1., 0.], [0., 1.]] + [[1., 0.]] * 62)
        assert_allclose(a[1][:2], [0., np.pi/2])
        self.assertIsNone(angles([[1., 0.], None] + [[1., 0.]]*63)[0]["max_rad"])
        self.assertIsNone(concentration(np.zeros((64, 24)))[0]["peak_measurement_h2"])
        self.assertEqual(autocorrelation(np.ones(24))["status"], "SHORT_OR_CONSTANT")

    def test_signed_chain_sums_and_kish(self):
        h = np.array([[3., -3.], [1., 1.]])
        a = concentration(h)[0]
        assert_allclose([a["peak_measurement_h2"], a["peak_chain_h2"]], [.45, 1.])
        a = weights(np.ones((4, 5)))
        assert_allclose([a["measurement_kish"], a["chain_kish"],
                         a["min_deleted_denominator_over_total"]], [20., 4., .75])

    def test_failed_deletion_stays_in_place(self):
        rows = self.groups["all"].copy()
        rows["conn"] = rows["conn"].copy()
        rows["conn"][19, 0, 1, 1] = -1
        brief, details = extract_group(self.route, rows, self.trace["weight"])
        self.assertEqual(brief["quality"]["S"]["invalid_deletions"], 1)
        self.assertIsNone(details["theta"]["S_main"][19])
        self.assertIsNone(details["theta"]["ratio_main"][19])
        self.assertEqual(brief["angle"]["missing"], 1)
        self.assertFalse(brief["deletion"]["S_main"]["available"])
        self.assertTrue(brief["deletion"]["J_main"]["available"])

    def test_alignment_and_blind_schema(self):
        rows = self.groups["all"].copy()
        rows["j"] = rows["j"][::-1]
        with self.assertRaises(ValueError):
            check_rows(self.trace, slice(None), rows)
        text = json.dumps(self.brief, allow_nan=False, default=lambda x: x.tolist())
        for key in ("theta", "gap", "roots", "projected_main", "direction", "delta"):
            self.assertNotIn('"' + key + '"', text)
        for group in self.brief["groups"].values():
            self.assertIsInstance(group["quality"]["ratio"], dict)
        self.assertEqual(len(self.brief["influence"]), 33)


if __name__ == "__main__":
    unittest.main()
