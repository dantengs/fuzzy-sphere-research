"""Synthetic cost and identity checks without solver execution."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"/"cal14"))
from placement import METHOD, candidates, fastest


def workers():
    for role, times in zip(METHOD, ((20., 15.), (35., 17.), (28., 20.))):
        for nt, seconds in enumerate(times, 1):
            yield dict(group=role, job=f"{role}{nt}", host="node", N=12, g=1.,
                       method=METHOD[role], M=3000 if role=="pair" else 4000,
                       threads=nt, matched=True, scaling_ok=True, elapsed_s=seconds, peak_gib=2.)


class Placement(unittest.TestCase):
    def test_cost_is_a_maximum_and_not_a_sum(self):
        pool = list(candidates(list(workers())))
        self.assertEqual(len(pool), 8)
        a,b,c = fastest(pool, [3,5,6])
        self.assertEqual([a["wall_s"],b["wall_s"],c["wall_s"]], [35.,20.,20.])
        self.assertEqual((c["pair"],c["J"],c["T"],c["cores"]), (1,2,2,5))
        self.assertEqual(c["peak_sum_gib"],6)
        self.assertAlmostEqual(c["reserved_core_h"]*3600,100)
        self.assertAlmostEqual(c["worker_core_h"]*3600,94)
        with self.assertRaises(ValueError):
            list(fastest(pool,[2]))

    def test_mixing_g_and_failed_pairs_is_rejected(self):
        raw = list(workers())
        for patch in (dict(matched=False),dict(g=.999),dict(threads=2),dict(scaling_ok=False),
                      dict(M=4000),dict(N=14),dict(peak_gib=float("nan")),dict(host="other")):
            with self.subTest(patch=patch), self.assertRaises(ValueError):
                list(candidates([dict(raw[0],**patch), *raw[1:]]))
        with self.assertRaises(ValueError):
            list(candidates(raw[2:]))


if __name__ == "__main__":
    unittest.main()
