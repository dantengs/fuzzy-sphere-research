"""Synthetic algebra and I/O tests. No historical data or physical spectra."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from io import StringIO
import json
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from contextlib import redirect_stdout, redirect_stderr
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from so3_ritz import cli, orbitals
from so3_ritz.solver import _depth_two, reduce_moments, solve


class Algebra(unittest.TestCase):
    def test_discrete_trace(self):
        for size in (1, 2, 3, 5, 7, 17, 38):
            for degree in range(6):
                w = orbitals._trace_weights(size, degree)
                for p in range(degree + 1):
                    self.assertEqual(sum(i**p for i in range(size)),
                                     sum(x*i**p for i,x in enumerate(w)))

    def test_bundle(self):
        for n in (2, 3, 5, 18):
            w = orbitals._bundle(n, (0, 0))
            self.assertEqual(w, tuple(comb(2*n-2, t) for t in range(2*n-1)))
        for n in (4, 17):
            # Tr(m)^2 and Tr(m^2) are different graphs.
            self.assertEqual(orbitals.orbital(n, "JJ", ((0,0),(1,1))), 0)
            self.assertEqual(orbitals.orbital(n, "JJ", ((0,1),(1,0))), Q(n**3-n,12))
        with self.assertRaises(ValueError):
            orbitals.orbital(3, "H", ((0,0),))

    def test_full_rank(self):
        # Manufactured symmetric two-point distribution on C = -1/2,+1/2.
        z = Q(6, 5*6)
        data = {"vac": (z, Q(0), z/4, z/4, Q(0))}
        with localcontext() as ctx:
            ctx.prec = 3
            point = reduce_moments(3, data)
        self.assertEqual(point["ranks"]["vac2"], 2)
        self.assertEqual(list(map(Decimal, point["roots"]["vac2"])),
                         [Decimal("2.5"), Decimal("7.5")])
        self.assertEqual(Decimal(point["offsets"]["S2"]), 5)
        self.assertEqual(Q(point["scalar"]["gap_squared"]), 25)
        self.assertEqual(Q(point["scalar"]["variance_H"]), Q(25, 4))

    def test_rank_cut_and_missing(self):
        # Exact equality with the strict threshold must discard the column.
        limit = Q(10**9 - 1, 10**9 + 1)
        for delta, expected in [(Q(-1, 10**20), 2), (Q(0), 1), (Q(1, 10**20), 1)]:
            m = limit + delta
            self.assertEqual(_depth_two(5, (Q(1), m, Q(1), Q(1), m))[0], expected)
        z = Q(1, 5)
        for v, expected in ((Q(0), 0), (Q(1,5), 1)):
            obj = reduce_moments(3, {"vac": tuple(z*v**k for k in (0,1,2,2,3))})
            self.assertEqual(obj["ranks"]["vac2"], expected)
            self.assertEqual(obj["roots"]["vac2"], [])
            self.assertIsNone(obj["offsets"]["S2"])
            self.assertIsNone(obj["scalar"]["gap_squared"])
            self.assertIsNone(obj["scalar"]["center_H"])

    def test_invalid(self):
        for n in (0, 1, -2, True, 3.0, "3"):
            with self.assertRaises((ValueError, TypeError)):
                solve(n)
        for v in ((Q(1,5), Q(1), Q(0), Q(0), Q(0)),
                  (Q(1,5), Q(0), Q(1), Q(2), Q(3)),
                  (Q(1,5), Q(0), Q(0), Q(0), Q(1)),  # null Cv, impossible m3
                  (Q(1,5), Q(1,5), Q(1,5), Q(1,5), Q(2,5)),
                  (Q(1,5), Q(-2,5), Q(4,5), Q(4,5), Q(-8,5)),
                  (Q(1,5), Q(0), 1., Q(1), Q(3))):
            with self.assertRaises((ValueError, TypeError)):
                reduce_moments(3, {"vac": v})


class Files(unittest.TestCase):
    def test_command(self):
        secret = "SYNTHETIC-HIDDEN-TEST"
        with TemporaryDirectory() as tmp, patch.object(cli, "solve") as solver:
            p = Path(tmp) / "result.json"
            args = ["--n", "17", "3", "--scalar-only", "--out", str(p)]
            solver.return_value = {"marker": secret}
            output = StringIO()
            with redirect_stdout(output), redirect_stderr(output):
                self.assertEqual(cli.main(args), 0)
                self.assertEqual(solver.call_count, 2)
                self.assertEqual(solver.call_args_list[0].args, (17,))
                self.assertEqual(solver.call_args_list[1].args, (3,))
                self.assertTrue(all(c.kwargs == {"scalar_only": True}
                                    for c in solver.call_args_list))
                b = p.read_bytes()
                self.assertEqual(json.loads(b)["points"], [{"marker": secret}] * 2)
                with self.assertRaises(SystemExit):
                    cli.main(args)
                self.assertEqual(p.read_bytes(), b)
                dest = Path(tmp) / "missing.json"
                solver.side_effect = ValueError(secret)
                self.assertNotEqual(cli.main(args[:-1] + [str(dest)]), 0)
                self.assertFalse(dest.exists())
            self.assertNotIn(secret, output.getvalue())
        with self.assertRaises(ValueError):
            cli.document([2, 2])
        with self.assertRaises(ValueError):
            cli.document([False])


if __name__ == "__main__":
    unittest.main()
