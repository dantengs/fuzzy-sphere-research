"""S1 guards against self-pair subtraction, swapped times and changed pins."""
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
import numpy as np

from frontend import singlet_study
from validation import singlet_trace as raw, singlet_compare as compare


class TraceTest(unittest.TestCase):
    def test_contract(self):
        self.assertEqual(sum(x[3] for x in singlet_study.ARMS),384)
        a = singlet_study.settings(3,384,"strong")
        self.assertEqual(a["pairs"][-1],[176,208])
        self.assertEqual(a["bridge_weight"],4)
        self.assertEqual(singlet_study.settings(2,192,"base")["relatives"],[0])
        self.assertEqual(len({singlet_study.settings(*x[:3])["task_id"] for x in singlet_study.ARMS}),6)

    def test_no_same_field_subtraction(self):
        rng = np.random.default_rng(152)
        w = rng.uniform(.01,.9,size=(4,6))
        p = rng.normal(size=(4,6,33,2))+1j*rng.normal(size=(4,6,33,2))
        b = rng.normal(size=(4,6,17,2,2))
        x = raw.fold(dict(weight=w,one=p,two=b,energy=w))
        for row in range(5):
            use = np.arange(4)!=row-1
            def mean(a):
                return np.average(a[use].reshape((-1,)+a.shape[2:]),axis=0,weights=w[use].ravel())
            y = mean(p)
            d = np.stack([np.outer(y[16+j],y[16-j]) for j in range(17)])
            np.testing.assert_allclose(x['connected'][row],mean(b)-d,atol=2e-15)
            np.testing.assert_allclose(x["energy"][row],mean(w))

    def test_zero_variance(self):
        e = dict(discrete=dict(connected=1.),continuous=dict(connected=.2))
        d = compare.compared(dict(quantity="connected",count=64,value=4.,se=0.),e,(),306)
        self.assertEqual(d["dt_effect"],.8)
        self.assertIsNone(d["excludes"])
        self.assertIsNone(d["z"])

    def test_pin(self):
        with TemporaryDirectory() as td:
            p = Path(td)
            (p/"x").write_bytes(b"a")
            pin = compare.publish(p,dict(schema="abc"))
            compare.verify(p,pin,"abc")
            (p/"x").write_bytes(b"b")
            with self.assertRaises(ValueError):
                compare.verify(p,pin,"abc")
