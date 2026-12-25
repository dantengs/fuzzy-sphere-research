"""Contract and numerical tests for the N=6--9 extrapolation builder."""
from __future__ import annotations

import csv
import hashlib
import json
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from unittest import mock
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import extrapolate_n6789_spectrum_bootstrap as subject


def csvrows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


class N6789ExtrapolationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.output = Path(__file__).resolve().parent / "_test_n6789_extrapolation_output"
        cls.report = subject.run(cls.output, make_plot=False)

    def test_fail_closed_admission(self) -> None:
        payload = json.loads(subject.N9VALID.read_text(encoding="utf-8"))
        payload["status"] = "failed"
        invalid = self.output / "invalid_validation.json"
        invalid.write_text(json.dumps(payload), encoding="utf-8")
        try:
            with mock.patch.object(subject, "N9VALID", invalid):
                with self.assertRaisesRegex(ValueError, "producer validation did not pass"):
                    subject.validate_spectrum_sources()
        finally:
            invalid.unlink(missing_ok=True)

    def test_authoritative_counts_raw_keys_and_paths(self) -> None:
        self.assertTrue(all(self.report["checks"].values()), self.report["checks"])
        self.assertEqual(self.report["counts"], {"inventory": 1203, "candidate_edges": 2317, "hypotheses": 22, "primary_branches": 10, "fits": 70, "continuum_bootstrap_edges": 11})
        inv = csvrows(self.output / "level_inventory_n6789.csv")
        self.assertEqual(Counter(r["norb"] for r in inv), Counter({"9": 691, "8": 180, "6": 179, "7": 153}))
        n9 = [r for r in inv if r["norb"] == "9"]
        member_keys = [tuple(key) for row in n9 for key in json.loads(row["raw_member_keys"])]
        raw = csvrows(subject.N9RAW)
        raw_keys = {(r["sector_index"], r["state_index"]) for r in raw}
        self.assertEqual(len(member_keys), len(set(member_keys)))
        self.assertEqual(set(member_keys), raw_keys)
        self.assertEqual(len(raw_keys), 1000)
        self.assertTrue(all(r["raw_representative_key"] and r["raw_key_provenance_status"].startswith("stable_keys_complete_partition") for r in n9))
        self.assertTrue(all("reconstructed" in r["validation_status"] for r in n9))
        statuses = csvrows(self.output / "n9_run_status.csv")
        self.assertEqual(len(statuses), 20)
        self.assertTrue(all(Path(r["csv_path"]).is_file() and Path(r["json_path"]).is_file() for r in statuses))
        self.assertTrue(all(r["csv_rows"] == "50" and r["exit_code"] == "0" and r["termination"] == "completed" for r in statuses))

    def test_complete_same_sector_edges_and_cardinality_warnings(self) -> None:
        inv = csvrows(self.output / "level_inventory_n6789.csv")
        seeds = csvrows(subject.OLD / "all_level_summary.csv")
        targetq = {(r["so5_rep_canonical"], r["spin"], r["fuzzy_parity"]) for r in seeds}
        pools = defaultdict(list)
        for row in inv:
            q = (row["so5_rep_canonical"], row["spin"], row["fuzzy_parity"])
            if q in targetq: pools[(row["norb"], q)].append(row)
        expected = set()
        for q in targetq:
            for nl in ("6", "7", "8", "9"):
                for nr in ("6", "7", "8", "9"):
                    if int(nl) < int(nr): expected.update((a["level_id"], b["level_id"]) for a in pools[(nl, q)] for b in pools[(nr, q)])
            self.assertGreater(len({len(pools[(str(n), q)]) for n in (6, 7, 8, 9)}), 1)
        edges = csvrows(self.output / "cross_n_candidate_edges.csv")
        self.assertEqual(len(edges), 2317)
        self.assertEqual({(r["left_level_id"], r["right_level_id"]) for r in edges}, expected)
        self.assertTrue(all(r["fingerprint_status"] == "not_available" and not r["fingerprint_value"] for r in edges))
        hyps = csvrows(self.output / "trajectory_hypotheses.csv")
        self.assertEqual(len(hyps), 22)
        self.assertTrue(all(r["ordinal_change_status"] == "sector_cardinality_changed_unresolved" for r in hyps))
        self.assertTrue(all(r["branch_uncertainty_status"] == "not_exhaustive" for r in hyps))
        self.assertTrue(all(r["continuum_identity_status"] == "ambiguous" and "sector_cardinality" in r["ambiguity_reason"] for r in hyps))
        members = csvrows(self.output / "trajectory_memberships.csv")
        self.assertEqual(len(members), 71)
        for h in hyps:
            member_sizes = sorted({r["norb"] for r in members if r["trajectory_id"] == h["trajectory_id"]})
            self.assertEqual(member_sizes, sorted(set(h["sizes_present"].split(";"))))

    def test_fit_package_exact_recalculation_and_envelope(self) -> None:
        inv = {r["level_id"]: r for r in csvrows(self.output / "level_inventory_n6789.csv")}
        memberships = csvrows(self.output / "trajectory_memberships.csv")
        fits = csvrows(self.output / "finite_size_fits.csv")
        diagnostics = csvrows(self.output / "fit_diagnostics.csv")
        by_branch = defaultdict(list)
        for member in memberships: by_branch[(member["trajectory_id"], member["branch_id"])].append(inv[member["level_id"]])
        expected_windows = {"N6_9_primary", "N6_9_M2_sensitivity", "N7_9_late", "M1_LOO_minus_N6", "M1_LOO_minus_N7", "M1_LOO_minus_N8", "M1_LOO_minus_N9"}
        fit_groups = defaultdict(list)
        for fit in fits: fit_groups[(fit["trajectory_id"], fit["branch_id"])].append(fit)
        self.assertEqual(len(fit_groups), 10)
        for key, group in fit_groups.items():
            self.assertEqual({r["window_id"] for r in group}, expected_windows)
            rows = sorted(by_branch[key], key=lambda r: int(r["norb"]))
            self.assertEqual([int(r["norb"]) for r in rows], [6, 7, 8, 9])
            y_by_n = {int(r["norb"]): float(r["delta"]) for r in rows}
            for fit in group:
                ns = np.array([int(v) for v in fit["sizes"].split(";")], float)
                degree = 2 if fit["model_id"].startswith("M2") else 1
                X = np.column_stack([(1 / ns) ** i for i in range(degree + 1)])
                y = np.array([y_by_n[int(n)] for n in ns])
                coef = np.linalg.lstsq(X, y, rcond=None)[0]
                residual = y - X @ coef
                self.assertAlmostEqual(float(fit["intercept"]), coef[0], places=12)
                self.assertAlmostEqual(float(fit["rss"]), float(residual @ residual), places=14)
                self.assertEqual(fit["conditioning_status"], "conditioning_pass")
                self.assertEqual(fit["continuum_identity_status"], "ambiguous_ordinal_provisional_not_state_fingerprint")
            aggregate = [d for d in diagnostics if d["fit_id"] == f"{key[0]}|{key[1]}|N6_9_primary" and d["diagnostic_type"] == "M1_LOOCV_RMSE"]
            self.assertEqual(len(aggregate), 1)
            held = [d for d in diagnostics if d["diagnostic_type"] == "M1_leave_one_out" and d["fit_id"].startswith(f"{key[0]}|{key[1]}|")]
            expected_rmse = np.sqrt(np.mean([float(d["residual"]) ** 2 for d in held]))
            self.assertAlmostEqual(float(aggregate[0]["loocv_rmse"]), expected_rmse, places=14)
        summaries = csvrows(self.output / "continuum_estimate_summary.csv")
        self.assertEqual(len(summaries), 10)
        for summary in summaries:
            group = fit_groups[(summary["trajectory_id"], summary["branch_id"])]
            intercepts = {r["window_id"]: float(r["intercept"]) for r in group}
            primary = intercepts["N6_9_primary"]
            estimators = list(intercepts.values())
            self.assertAlmostEqual(float(summary["model_spread"]), abs(intercepts["N6_9_M2_sensitivity"] - primary), places=14)
            self.assertAlmostEqual(float(summary["window_spread"]), abs(intercepts["N7_9_late"] - primary), places=14)
            self.assertAlmostEqual(float(summary["envelope_lower"]), min(estimators), places=14)
            self.assertAlmostEqual(float(summary["envelope_upper"]), max(estimators), places=14)
            self.assertEqual(summary["continuum_identity_status"], "ambiguous")
            self.assertEqual(summary["branch_uncertainty_status"], "not_exhaustive")
            self.assertEqual(summary["uncertainty_language"], "non_statistical_model_window_holdout_branch_sensitivity_envelope")
            self.assertFalse(summary["branch_spread"] or summary["numerical_bound_lower"] or summary["numerical_bound_upper"])

    def test_contract_schemas_bootstrap_nonidentification_and_dispositions(self) -> None:
        summary = csvrows(self.output / "continuum_estimate_summary.csv")
        required_summary = {"continuum_candidate_id", "trajectory_id", "branch_status", "primary_fit_id", "delta_infinity_primary", "model_spread", "window_spread", "loo_spread", "branch_spread", "envelope_lower", "envelope_upper", "numerical_bound_lower", "numerical_bound_upper", "uncertainty_language", "bootstrap_scope_status", "summary_status"}
        self.assertTrue(required_summary.issubset(summary[0]))
        edges = csvrows(self.output / "continuum_bootstrap_edges.csv")
        required_edges = {"edge_id", "continuum_candidate_id", "bootstrap_root_id", "delta_infinity_primary", "envelope_lower", "envelope_upper", "residual_pct_envelope_lower", "residual_pct_envelope_upper", "assignment_status", "ambiguity_group_id", "comparison_eligible"}
        self.assertTrue(required_edges.issubset(edges[0]))
        self.assertTrue(all(r["fuzzy_parity"] == "+" and r["identity_status"] == "not_identified" for r in edges))
        self.assertTrue(all(r["assignment_tier"] == "multi_root_unassigned" and r["assignment_status"] == "all_co_sector_roots_retained_unassigned" for r in edges))
        by_candidate = defaultdict(list)
        for edge in edges: by_candidate[edge["continuum_candidate_id"]].append(edge)
        self.assertTrue(all(sum(r["diagnostic_nearest"] == "True" for r in rows) == 1 for rows in by_candidate.values()))
        roots = csvrows(self.output / "bootstrap_root_raw57.csv")
        self.assertEqual((len(roots), sum(r["comparison_eligible"] == "True" for r in roots)), (57, 43))
        current = [r for r in roots if r["protected_status"] == "current"]
        self.assertEqual(len(current), 1); self.assertEqual(current[0]["comparison_eligible"], "True")
        codes = Counter(r["disposition"] for r in csvrows(self.output / "dispositions.csv"))
        self.assertEqual(codes["ordinal_cardinality_warning"], 22)
        self.assertEqual(codes["excluded_raw_root"], 14)
        self.assertEqual(codes["unavailable_numerical_uncertainty"], 10)
        self.assertEqual(codes["branch_uncertainty_not_exhaustive"], 10)
        self.assertEqual(codes["ambiguous_or_missing_primary_sizes"], 12)
        self.assertEqual(codes["out_of_scope_odd_fuzzy_exchange"], 11)
        self.assertEqual(codes["no_lambda19_root"], 1)

    def test_validation_manifest_freeze_and_full_determinism(self) -> None:
        validation = json.loads((self.output / "validation_report.json").read_text(encoding="utf-8"))
        self.assertEqual(validation["status"], "conditional_producer_native_raw_key_unavailable")
        self.assertEqual(len(validation["gates"]), 23)
        self.assertTrue(all(g["status"] == "pass" and {"expected", "observed", "evidence_path"}.issubset(g) for g in validation["gates"]))
        manifest = json.loads((self.output / "source_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(len(manifest), 12)
        self.assertTrue(all(Path(row["absolute_path"]).is_file() and subject.digest(Path(row["absolute_path"])) == row["sha256"] for row in manifest))
        self.assertTrue(any(row["source_role"] == "trajectory_hint_registry" for row in manifest))
        self.assertTrue(any(row["source_role"] == "source_snapshot_manifest" for row in manifest))
        frozen = json.loads((self.output / "trajectory_fit_freeze.json").read_text(encoding="utf-8"))
        self.assertEqual(len(frozen), 8)
        self.assertTrue(all(subject.digest(self.output / name) == sha for name, sha in frozen.items()))
        stable = [p.name for p in self.output.iterdir() if p.suffix in {".csv", ".json", ".md"}]
        before = {name: hashlib.sha256((self.output / name).read_bytes()).hexdigest() for name in stable}
        subject.run(self.output, make_plot=False)
        after = {name: hashlib.sha256((self.output / name).read_bytes()).hexdigest() for name in stable}
        self.assertEqual(before, after)
        self.assertFalse(any(r["norb"] == "10" for r in csvrows(self.output / "level_inventory_n6789.csv")))
        self.assertFalse(any("lambda23" in json.dumps(row).lower() for row in manifest))


if __name__ == "__main__":
    unittest.main()
