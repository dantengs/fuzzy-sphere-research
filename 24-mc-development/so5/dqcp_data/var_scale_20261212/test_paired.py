"""Synthetic fixtures only. No files emitted or solver runs."""
import json
import unittest

import numpy as np
from scipy.linalg import eigh

import paired as p


def fixture(n, count=15):
    plan = json.loads((p.HERE / f"n{n}.json").read_text())
    old = json.loads((p.HERE / "historical/historical.json").read_text(encoding="utf-8"))[str(n)]
    c = plan["config"]
    rng = np.random.default_rng(123)
    ids = rng.permutation(count)
    streams = [p.stream(c["root_seed"], c["task_id"], i) for i in ids]
    w = rng.uniform(10, 100, (count, 3))
    t = np.array(old["config"]["taus"])
    a = np.array([[1, 0.5j], [0.1, 1.]])
    mean = (a * np.exp(-t[:, None, None]*np.array([1.2, 4.5]))) @ a.conj().T
    noise = rng.normal(size=(2, count, 3) + mean.shape)
    x = (mean + (noise[0]+1j*noise[1])*0.004)*w[:, :, None, None, None]
    data = dict(id=ids, streams=np.array(streams), weight=w, **{key:x for key in p.CHANNELS})
    return plan, old, data


def independent(plan, old, data):
    """Re-sum each deletion from scratch. Solve the Hermitian generalized system."""
    t = np.array(old["config"]["taus"])
    w, ids, y = data["weight"], data["id"], data["phi_perp"]

    def rerun(keep):
        def ratio(mask):
            return y[mask].sum(axis=(0, 1))/w[mask].sum()

        train = ratio(keep & (ids % 3 == 0))
        held = ratio(keep & (ids % 3 != 0))
        metric, later = [(a+a.conj().T)/2 for a in train[[2, 6]]]
        v = eigh(later, metric)[1][:, -1]
        signal = np.stack([ratio(keep)[:, 0, 0], held[:, 0, 0], v.conj()@held@v])
        ols = []
        for delay in [0, .20]:
            a, b = np.array(plan["window"]) + delay
            mask = (a-1e-10 <= t) & (t <= b+1e-10)
            design = np.column_stack((np.ones(mask.sum()), t[mask]))
            fit = -np.linalg.lstsq(design, np.log(signal[:, mask].real.T), rcond=None)[0][1]
            ols.append(np.r_[fit, fit[2]-fit[1]])
        return np.stack([*ols, ols[1]-ols[0]])

    full = rerun(ids >= 0)
    deleted = np.stack([rerun(ids != i) for i in ids])

    def var(x):
        return np.var(x, axis=0)*(len(x)-1)

    a, b = var(deleted[ids % 3 == 0]), var(deleted[ids % 3 != 0])
    se = np.sqrt(a+b)
    se[:, 0] = np.sqrt(var(deleted)[:, 0])
    return full, se, np.sqrt(a), np.sqrt(b)


class TestPaired(unittest.TestCase):
    def test_retraining(self):
        for n in [8, 12]:
            plan, old, data = fixture(n)
            out = p.analyze(n, data, plan, old, partial=True)
            json.dumps(out, allow_nan=False)
            self.assertIn("中期", p.render({str(n):out}))
            self.assertEqual(out["n_training"], 5)
            self.assertEqual(out["n_validation"], 10)
            ch = out["channels"]["phi_perp"]
            self.assertEqual(ch["native"]["training"]["status"], "SOLVED")
            fields = ["value", "se", "se_train", "se_validation"]
            for key, want in zip(fields, independent(plan, old, data)):
                names = ["all", "baseline", "optimized", p.DIFF]
                start = 1 if key.startswith("se_") else 0
                got = [[ch["ols"][win][name][key] for name in names[start:]]
                       for win in ("original", "delayed", p.DRIFT)]
                np.testing.assert_allclose(got, want[:, start:], rtol=0, atol=2e-13)
            self.assertGreater(ch["ols"]["original"][p.DIFF]["se_train"], 0)

    def test_integrity(self):
        plan, old, data = fixture(8)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            p.analyze(8, data, plan, old)
        data["streams"] = np.roll(data["streams"], 1)
        with self.assertRaisesRegex(ValueError, "RNG"):
            p.analyze(8, data, plan, old, partial=True)

    def test_singular_and_nonpositive(self):
        plan, old, data = fixture(8)
        data["dJ"] = data["dJ"].copy()
        data["dJ"][:, :, :, 1, 1] = -1
        data["dT"] = data["dT"].copy()
        data["dT"][:, :, 19, 0, 0] = -1
        out = p.analyze(8, data, plan, old, partial=True)
        lost = out["channels"]["dJ"]["ols"]["original"]
        self.assertTrue("value" in lost["baseline"])
        self.assertEqual(lost["optimized"]["reason"], "NONPOSITIVE_METRIC_DIAGONAL")
        c = out["channels"]["dT"]["ols"]
        self.assertTrue("value" in c["original"]["all"])
        for key in ("delayed", p.DRIFT):
            self.assertEqual(c[key]["baseline"]["status"], "UNRESOLVED")


if __name__ == "__main__":
    unittest.main()
