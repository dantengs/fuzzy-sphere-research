from __future__ import annotations

import unittest

import summarize_so5_dqcp_vu_ope as summarize


class OpeSensitivityTests(unittest.TestCase):
    def test_comparison_is_relative_to_fixed_paper_point(self) -> None:
        points = []
        for offset, value in [(-0.015, 0.9), (0.0, 1.0), (0.015, 1.2)]:
            point = {
                "nm": 6, "v_over_u": 0.8617 + offset,
                "offset_from_paper": offset, "is_paper_point": offset == 0.0,
            }
            point.update({name: value for name in summarize.QUANTITIES})
            points.append(point)
        rows = summarize.comparison_rows(points)
        target = next(row for row in rows if row["quantity"] == "f_phi_phi_s" and row["offset_from_paper"] == "0.015")
        self.assertAlmostEqual(float(target["relative_difference"]), 0.2)

    def test_central_derivative_uses_symmetric_neighbours(self) -> None:
        points = []
        for offset, value in [(-0.015, 0.97), (0.0, 1.0), (0.015, 1.03)]:
            point = {
                "nm": 6, "v_over_u": 0.8617 + offset,
                "offset_from_paper": offset, "is_paper_point": offset == 0.0,
            }
            point.update({name: value for name in summarize.QUANTITIES})
            points.append(point)
        rows = summarize.derivative_rows(points)
        self.assertAlmostEqual(float(rows[0]["derivative"]), 2.0)


if __name__ == "__main__":
    unittest.main()
