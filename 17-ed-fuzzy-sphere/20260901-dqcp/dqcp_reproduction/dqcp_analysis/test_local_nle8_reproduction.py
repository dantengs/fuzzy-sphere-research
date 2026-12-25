from __future__ import annotations

import csv
import math
import unittest
from pathlib import Path


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


class LocalNLe8ReproductionTests(unittest.TestCase):
    def test_ising_all_thirteen_are_available_at_n6_and_n8(self) -> None:
        rows = {int(row["nm"]): row for row in read_rows(RESULTS / "ising_table1_ope_n4_n8.csv")}
        target_columns = [
            "f_sigma_sigma_epsilon_density",
            "f_epsilon_epsilon_epsilon_composite_corrected",
            "f_sigma_sigma_epsilon_prime",
            "f_epsilon_epsilon_epsilon_prime_composite",
            "f_sigma_prime_sigma_epsilon_density",
            "f_sigma_prime_sigma_epsilon_prime",
            "f_sigma_prime_epsilon_sigma_prime_composite",
            "f_sigma_sigma_stress",
            "f_sigma_prime_sigma_stress",
            "f_epsilon_epsilon_stress_composite",
            "f_stress_stress_epsilon_composite",
            "f_sigma_spin2_epsilon",
            "f_sigma_spin2_epsilon_prime",
        ]
        self.assertEqual(len(target_columns), 13)
        for size in (6, 8):
            self.assertTrue(all(math.isfinite(float(rows[size][name])) for name in target_columns))
            self.assertLess(float(rows[size]["epsilon_l0_identity_error"]), 1e-12)
            self.assertLess(float(rows[size]["conjugacy_error"]), 1e-12)
            self.assertLess(float(rows[size]["max_h_residual"]), 1e-7)
            self.assertGreater(float(rows[size]["signed_f_sigma_sigma_epsilon"]), 0.0)
            self.assertGreater(float(rows[size]["signed_f_epsilon_epsilon_epsilon"]), 0.0)
            self.assertLess(float(rows[size]["signed_f_sigma_prime_sigma_stress"]), 0.0)

    def test_ising_registry_is_paper_ordered_and_honest(self) -> None:
        rows = read_rows(RESULTS / "ising_table1_reproduction_nle8.csv")
        self.assertEqual([int(row["paper_index"]) for row in rows], list(range(1, 14)))
        self.assertTrue(all(row["interpretation"] == "raw_Nle8_diagnostic_not_paper_fit" for row in rows))
        epsilon_stress = next(row for row in rows if row["quantity"] == "f_epsilon_epsilon_stress")
        self.assertIn(
            "Oepsilon_l2_estimator_implemented_and_evaluated",
            epsilon_stress["coverage_status"],
        )

    def test_dqcp_paper_window_and_stress_conversion(self) -> None:
        rows = {row["quantity"]: row for row in read_rows(RESULTS / "dqcp_ope_finite_size_fits.csv")}
        for quantity in ("f_phi_phi_s", "f_phi_phi_j", "f_phi_phi_t", "f_phi_phi_stress"):
            self.assertEqual(rows[quantity]["sizes"], "5;6;7;8;9")
            self.assertEqual(rows[quantity]["status"], "paper_window_reconstructed_n5_tuning")
        self.assertLess(abs(float(rows["f_phi_phi_s"]["linear_intercept"]) - 0.235), 1e-4)
        self.assertLess(abs(float(rows["f_phi_phi_j"]["linear_intercept"]) - 0.771), 4e-4)
        self.assertLess(abs(float(rows["f_phi_phi_t"]["linear_intercept"]) - 1.242), 2e-4)
        stress = rows["f_phi_phi_stress"]
        self.assertLess(abs(float(stress["linear_intercept"]) - math.sqrt(2) * 0.121), 3e-4)

    def test_table_ii_n6_n8_all_rows_round_to_paper(self) -> None:
        for size in (6, 8):
            rows = read_rows(RESULTS / f"table2_comparison_nm{size}_local.csv")
            self.assertEqual(len(rows), 12)
            self.assertLessEqual(max(float(row["absolute_error"]) for row in rows), 5e-4)


if __name__ == "__main__":
    unittest.main()
