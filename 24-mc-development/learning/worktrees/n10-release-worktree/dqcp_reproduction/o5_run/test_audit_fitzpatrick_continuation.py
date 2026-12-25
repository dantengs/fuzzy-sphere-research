"""Small artifact fixtures; run: python -B -m unittest test_audit_fitzpatrick_continuation."""

import contextlib
import csv
import io
import json
from pathlib import Path
import tempfile
import unittest

import audit_fitzpatrick_continuation as audit


def fixture(*, legacy=False, **changes):
    row = {
        "nm": "6", "u1": "0.197", "h1": "-0.0985",
        "nstates": "48", "target_nstates": "48", "anchor_nstates": "64",
        "scale": "stress", "eig_tol": "1e-8", "scalar_delta_max": "6",
        "model": "ordinary-o5-six-flavor-nu1",
        "hamiltonian": "density-u1*gradient+h1*field",
        "sector_convention": "highest-weight-C2vector2",
        "generator_source_sha256": "a" * 64, "manifest_sha256": "b" * 64,
        "julia_version": "1.10.12", "fuzzified_version": "1.3.0",
        "lambda_s_k": "0.3", "lambda_t2_k": "0.85",
        "lambda_sprime_k_candidate": "0.00001", "delta_sprime_k_candidate": "3.5",
        "descendant_k2_cft_ratio": "0.9", "fidelity_phi_improved": "0.99",
        "fidelity_t2_improved": "0.995", "delta_phi": "0.527",
        "delta_s": "1.56", "delta_t2": "1.23", "delta_stress": "3",
        "delta_current": "2", "generator_fit_accepted": "true",
        "local_validation_accepted": "true", "projection_accepted_singlet": "true",
        "projection_accepted_vector": "true", "projection_accepted_t2": "true",
        "k2_spectrum_singlet": "0;0;0.02;3.2", "k2_spectrum_vector": "0;0.03;1.6",
        "k2_spectrum_t2": "0;0;0.27;2.3", "projection_dim_singlet": "3",
        "classification_sprime": "candidate", "descendant_branch": "unconfirmed",
    }
    if legacy:
        for name, alias in audit.LEGACY_DIMS.items():
            row[alias] = row.pop(name)
        for name in ("scale", "eig_tol", "scalar_delta_max", "delta_stress", "delta_current", "local_validation_accepted"):
            row.pop(name)
        for name in audit.BUILD_PROVENANCE_FIELDS:
            row.pop(name)
    row.update({key: str(value) for key, value in changes.items()})
    return row


class ArtifactAuditTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)

    def write(self, name, *rows):
        path = self.root / name
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        return path

    def run_cli(self, *args):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            code = audit.main([str(arg) for arg in args])
        return code, json.loads(output.getvalue())

    def compare(self, left, right, *, cutoff=False, extra=()):
        a = self.write("left.csv", left)
        b = self.write("right.csv", right)
        pair = ("--coarse", a, "--fine", b) if cutoff else ("--baseline", a, "--candidate", b)
        return self.run_cli(*pair, *extra)

    def test_legacy_to_modern_stress_regression(self):
        code, report = self.compare(fixture(legacy=True), fixture(scalar_delta_max="Inf"))
        self.assertEqual(code, 0)
        self.assertTrue(report["regression_passed"])
        self.assertFalse(report["physical_accepted"])
        row = report["regression"]["rows"][0]
        self.assertEqual(len(row["reference"]["assumptions"]), 3)
        self.assertEqual(row["reference"]["scalar_delta_max"], "Inf")
        self.assertEqual(len(row["uncompared_dimensions"]), 2)
        self.assertTrue(row["candidate"]["flags"]["local_validation_accepted"])

    def test_required_missing_invalid_and_nonfinite_fail_closed(self):
        for name in ("u1", "h1", "nm", "nstates", "eig_tol", "scale", "scalar_delta_max", *audit.MAIN_DIMS,
                     *audit.OPES, *audit.DIAGNOSTIC_SCALARS, "delta_sprime_k_candidate",
                     *audit.SPECTRA, *audit.MODERN_FLAGS):
            for bad in (None, "", "NaN"):
                if name == "delta_current" and bad == "NaN":
                    continue  # Explicit scale-specific test below covers this valid stress diagnostic.
                with self.subTest(field=name, bad=bad):
                    candidate = fixture()
                    if bad is None:
                        del candidate[name]
                    else:
                        candidate[name] = bad
                    code, report = self.compare(fixture(), candidate)
                    self.assertEqual(code, 1)
                    self.assertFalse(report["regression_passed"])
                    self.assertFalse(report["physical_accepted"])

    def test_nonfinite_legacy_cannot_default(self):
        for field in ("eig_tol", "scale", "delta_phi_stress"):
            with self.subTest(field=field):
                code, report = self.compare(fixture(legacy=True), fixture(legacy=True, **{field: "NaN"}))
                self.assertEqual(code, 1)
                self.assertFalse(report["regression_passed"])

    def test_stress_regression_allows_nan_current_but_requires_field(self):
        code, report = self.compare(fixture(legacy=True), fixture(scalar_delta_max="Inf", delta_current="NaN"))
        self.assertEqual(code, 0)
        self.assertTrue(report["regression_passed"])
        self.assertFalse(report["physical_accepted"])
        code, report = self.compare(fixture(delta_current="NaN"), fixture(delta_current="NaN"))
        self.assertEqual(code, 0)
        row = report["regression"]["rows"][0]
        self.assertIsNone(row["candidate"]["scalars"]["delta_current"])
        self.assertNotIn("delta_current", row["scalar_checks"])
        self.assertIn("not computed", row["uncompared_dimensions"][0]["reason"])
        missing = fixture()
        del missing["delta_current"]
        self.assertEqual(self.compare(fixture(), missing)[0], 1)
        for value in ("Inf", "-Inf", "", "not-a-number"):
            self.assertEqual(self.compare(fixture(), fixture(delta_current=value))[0], 1)

    def test_scale_anchors_and_current_diagnostics_remain_strict(self):
        self.assertEqual(self.compare(fixture(), fixture(delta_stress=3.0001))[0], 1)
        coarse = fixture(scale="current")
        self.assertEqual(self.compare(coarse, fixture(scale="current", anchor_nstates=96), cutoff=True)[0], 0)
        for field, value in (("delta_current", "NaN"), ("delta_current", "Inf"),
                             ("delta_current", "2.0001"), ("delta_stress", "NaN"),
                             ("delta_stress", "Inf"), ("delta_phi", "NaN")):
            with self.subTest(field=field, value=value):
                code, report = self.compare(coarse, fixture(scale="current", anchor_nstates=96, **{field: value}), cutoff=True)
                self.assertEqual(code, 1)
                self.assertFalse(report["cutoff_comparison_passed"])
        missing = fixture(scale="current", anchor_nstates=96)
        del missing["delta_current"]
        self.assertEqual(self.compare(coarse, missing, cutoff=True)[0], 1)

    def test_wrong_couplings_scale_and_provenance(self):
        for changes in ({"u1": "0.198"}, {"h1": "-0.0986"}, {"scale": "current"},
                        {"model": "other"}, {"provenance_basis": "different"},
                        {"eig_tol": "2e-8"}, {"eig_tol": "0"}):
            with self.subTest(changes=changes):
                code, report = self.compare(fixture(), fixture(**changes))
                self.assertEqual(code, 1)
                self.assertFalse(report["regression_passed"])
        candidate = fixture()
        del candidate["model"]
        self.assertEqual(self.compare(fixture(), candidate)[0], 1)

    def test_legacy_missing_identifiers_are_recorded_not_inferred(self):
        old = fixture(legacy=True)
        for field in audit.ORDINARY_O5_IDENTIFIERS:
            del old[field]
        new = fixture(scalar_delta_max="Inf", delta_current="NaN")
        code, report = self.compare(old, new)
        self.assertEqual(code, 0)
        self.assertTrue(report["regression_passed"])
        self.assertFalse(report["physical_accepted"])
        row = report["regression"]["rows"][0]
        for field, value in audit.ORDINARY_O5_IDENTIFIERS.items():
            self.assertNotIn(field, row["reference"]["provenance"])
            self.assertEqual(row["candidate"]["provenance"][field], value)
            self.assertIn(f"legacy stress baseline {field}: not recorded; no value inferred",
                          row["reference"]["assumptions"])
        # Older candidate artifacts may also predate these columns; no values
        # are fabricated for either side of a recognized legacy regression.
        for field in audit.ORDINARY_O5_IDENTIFIERS:
            del new[field]
        code, report = self.compare(old, new)
        self.assertEqual(code, 0)
        for field in audit.ORDINARY_O5_IDENTIFIERS:
            self.assertNotIn(field, report["regression"]["rows"][0]["candidate"]["provenance"])

    def test_legacy_exception_rejects_wrong_or_blank_candidate_identifiers(self):
        old = fixture(legacy=True)
        for field in audit.ORDINARY_O5_IDENTIFIERS:
            del old[field]
        for field in audit.ORDINARY_O5_IDENTIFIERS:
            for value in ("other", "", "NaN"):
                with self.subTest(field=field, value=value):
                    code, report = self.compare(old, fixture(scalar_delta_max="Inf", **{field: value}))
                    self.assertEqual(code, 1)
                    self.assertFalse(report["regression_passed"])
                    self.assertIn(f"candidate {field}: unsupported ordinary O5 identifier",
                                  report["regression"]["rows"][0]["errors"])

    def test_legacy_present_identifier_mismatch_is_never_exempt(self):
        for field in audit.ORDINARY_O5_IDENTIFIERS:
            for value in ("other", ""):
                with self.subTest(field=field, value=value):
                    code, report = self.compare(fixture(legacy=True, **{field: value}),
                                                fixture(scalar_delta_max="Inf"))
                    self.assertEqual(code, 1)
                    self.assertIn(f"{field}: missing or mismatched provenance",
                                  report["regression"]["rows"][0]["errors"])
        # The exception is directional: it never excuses a missing candidate
        # identifier when that identifier was recorded in the baseline.
        new = fixture(scalar_delta_max="Inf")
        del new["model"]
        self.assertEqual(self.compare(fixture(legacy=True), new)[0], 1)
        self.assertEqual(self.compare(fixture(legacy=True, provenance_basis="basis-a"),
                                     fixture(scalar_delta_max="Inf"))[0], 1)

    def test_modern_provenance_missing_on_either_or_both_sides_rejected(self):
        for cutoff in (False, True):
            for field in audit.ORDINARY_O5_IDENTIFIERS:
                for missing in ("left", "right", "both"):
                    with self.subTest(cutoff=cutoff, field=field, missing=missing):
                        left = fixture()
                        right = fixture(anchor_nstates=96 if cutoff else 64)
                        if missing in ("left", "both"):
                            del left[field]
                        if missing in ("right", "both"):
                            del right[field]
                        code, report = self.compare(left, right, cutoff=cutoff)
                        self.assertEqual(code, 1)
                        key = "cutoff_comparison_passed" if cutoff else "regression_passed"
                        self.assertFalse(report[key])
                        mode = "cutoff" if cutoff else "regression"
                        self.assertFalse(any("not recorded" in item for item in
                                             report[mode]["rows"][0]["reference"]["assumptions"]))

    def test_cutoff_rejects_wrong_identifiers_even_if_both_sides_match(self):
        for field in audit.ORDINARY_O5_IDENTIFIERS:
            for left_value in ("other", audit.ORDINARY_O5_IDENTIFIERS[field]):
                with self.subTest(field=field, left_value=left_value):
                    code, report = self.compare(fixture(**{field: left_value}),
                                                fixture(anchor_nstates=96, **{field: "other"}), cutoff=True)
                    self.assertEqual(code, 1)
                    self.assertFalse(report["cutoff_comparison_passed"])

    def test_cutoff_build_provenance_requires_both_recorded_and_matching(self):
        for field in audit.BUILD_PROVENANCE_FIELDS:
            for missing in ("left", "right", "both"):
                with self.subTest(field=field, missing=missing):
                    left, right = fixture(), fixture(anchor_nstates=96)
                    if missing in ("left", "both"):
                        del left[field]
                    if missing in ("right", "both"):
                        del right[field]
                    code, report = self.compare(left, right, cutoff=True)
                    self.assertEqual(code, 1)
                    self.assertFalse(report["cutoff_comparison_passed"])
                    self.assertIn(f"{field}: missing or mismatched cutoff build provenance",
                                  report["cutoff"]["rows"][0]["errors"])
            changed = "c" * 64 if field.endswith("_sha256") else "9.9.9"
            code, report = self.compare(fixture(), fixture(anchor_nstates=96, **{field: changed}), cutoff=True)
            self.assertEqual(code, 1)
            check = report["cutoff"]["rows"][0]["build_provenance_comparison"][field]
            self.assertTrue(check["used_for_pass"])
            self.assertFalse(check["matches"])
        self.assertEqual(self.compare(fixture(), fixture(anchor_nstates=96, generator_source_sha256="A" * 64),
                                      cutoff=True)[0], 0)

    def test_regression_build_changes_are_recorded_without_inference(self):
        code, report = self.compare(fixture(legacy=True), fixture(scalar_delta_max="Inf"))
        self.assertEqual(code, 0)
        row = report["regression"]["rows"][0]
        for field in audit.BUILD_PROVENANCE_FIELDS:
            self.assertNotIn(field, row["reference"]["provenance"])
            check = row["build_provenance_comparison"][field]
            self.assertIsNone(check["reference"])
            self.assertEqual(check["candidate"], fixture()[field])
            self.assertFalse(check["used_for_pass"])
        code, report = self.compare(fixture(), fixture(generator_source_sha256="c" * 64,
                                                       manifest_sha256="d" * 64, julia_version="1.11.0"))
        self.assertEqual(code, 0)
        self.assertFalse(report["physical_accepted"])
        self.assertFalse(report["regression"]["rows"][0]["build_provenance_comparison"]
                         ["generator_source_sha256"]["matches"])

    def test_malformed_recorded_build_provenance_fails_closed(self):
        for field in audit.BUILD_PROVENANCE_FIELDS:
            for value in ("", "NaN", "unverified", "0"):
                with self.subTest(field=field, value=value):
                    code, report = self.compare(fixture(), fixture(**{field: value}))
                    self.assertEqual(code, 1)
                    self.assertFalse(report["regression_passed"])

    def test_regression_absolute_budget_and_ignored_fragile_fields(self):
        for delta, expected in ((4e-8, 0), (6e-8, 1)):
            code, _ = self.compare(fixture(), fixture(lambda_s_k=0.3 + delta))
            self.assertEqual(code, expected)
        code, report = self.compare(
            fixture(compute_seconds="1", constraint_condition="2", closure_margin_singlet="0.1"),
            fixture(compute_seconds="9999", constraint_condition="99999", closure_margin_singlet="-0.1",
                    threshold_dim_singlet="99", eig_tol="1e-10"),
        )
        self.assertEqual(code, 0)
        self.assertIn("threshold_dim_singlet", report["regression"]["rows"][0]["subspace_differences"])

    def test_regression_compares_complete_spectra(self):
        for value in ("0;0;0.02;3.3", "0;0;0.02;3.2;4"):
            code, report = self.compare(fixture(), fixture(k2_spectrum_singlet=value))
            self.assertEqual(code, 1)
            self.assertFalse(report["regression_passed"])

    def test_cutoff_growth_and_different_subspaces_pass(self):
        code, report = self.compare(fixture(), fixture(
            anchor_nstates=96, eig_tol="1e-9", projection_dim_singlet=5,
            k2_spectrum_singlet="0;0;0.02;3.6;4;5", classification_sprime="changed",
        ), cutoff=True)
        self.assertEqual(code, 0)
        self.assertTrue(report["cutoff_comparison_passed"])
        self.assertFalse(report["physical_accepted"])
        row = report["cutoff"]["rows"][0]
        spectrum = row["spectrum_checks"]["k2_spectrum_singlet"]
        self.assertEqual(spectrum["length_difference"], 2)
        self.assertEqual(spectrum["candidate_tail"], [4.0, 5.0])
        self.assertFalse(spectrum["used_for_pass"])
        self.assertEqual(len(row["candidate"]["spectra"]["k2_spectrum_singlet"]), 6)
        self.assertIn("projection_dim_singlet", row["subspace_differences"])
        self.assertEqual(row["candidate"]["classification_data"]["classification_sprime"], "changed")

    def test_inf_or_legacy_scalar_window_never_certifies_cutoff(self):
        for left, right in (
            (fixture(legacy=True), fixture(legacy=True, anchor_nstates=96)),
            (fixture(legacy=True, scalar_delta_max="Inf"), fixture(anchor_nstates=96, scalar_delta_max="Inf")),
            (fixture(scalar_delta_max="Inf"), fixture(anchor_nstates=96, scalar_delta_max="Inf")),
            (fixture(scalar_delta_max="Inf"), fixture(anchor_nstates=96)),
            (fixture(), fixture(anchor_nstates=96, scalar_delta_max="Inf")),
            (fixture(legacy=True, scalar_delta_max=6), fixture(anchor_nstates=96)),
        ):
            with self.subTest(left=left.get("scalar_delta_max"), right=right.get("scalar_delta_max")):
                code, report = self.compare(left, right, cutoff=True)
                self.assertEqual(code, 1)
                self.assertFalse(report["cutoff_comparison_passed"])
                self.assertFalse(report["physical_accepted"])
                self.assertTrue(report["cutoff"]["rows"][0]["errors"])

    def test_scalar_window_mismatch_and_invalid_values_fail_closed(self):
        for value in ("7", "NaN", "-Inf", "0", "-1", ""):
            with self.subTest(value=value):
                code, report = self.compare(fixture(), fixture(anchor_nstates=96, scalar_delta_max=value), cutoff=True)
                self.assertEqual(code, 1)
                self.assertFalse(report["cutoff_comparison_passed"])
        self.assertEqual(self.compare(fixture(legacy=True), fixture())[0], 1)
        self.assertEqual(self.compare(fixture(legacy=True), fixture(legacy=True))[0], 0)

    def test_cutoff_unchanged_decreased_or_solver_worsened(self):
        for changes in ({}, {"nstates": 47, "anchor_nstates": 96},
                        {"target_nstates": 47, "anchor_nstates": 96},
                        {"nstates": 96, "anchor_nstates": 63},
                        {"anchor_nstates": 96, "eig_tol": "2e-8"},
                        {"anchor_nstates": 96, "scale": "current"},
                        {"anchor_nstates": 96, "u1": "0.2"}):
            with self.subTest(changes=changes):
                code, report = self.compare(fixture(), fixture(**changes), cutoff=True)
                self.assertEqual(code, 1)
                self.assertFalse(report["cutoff_comparison_passed"])

    def test_cutoff_all_low_observables_have_budgets(self):
        for field in (*audit.MAIN_DIMS, "delta_sprime_k_candidate", *audit.DIAGNOSTIC_SCALARS):
            for delta, expected in ((0.004, 0), (0.006, 1)):
                with self.subTest(field=field, delta=delta):
                    scale = "current" if field == "delta_stress" else "stress"
                    code, _ = self.compare(fixture(scale=scale), fixture(
                        scale=scale, anchor_nstates=96, **{field: float(fixture()[field]) + delta},
                    ), cutoff=True)
                    self.assertEqual(code, expected)
        for field in audit.OPES:
            value = float(fixture()[field])
            budget = 1e-4 + 0.02 * abs(value)
            for fraction, expected in ((0.9, 0), (1.1, 1)):
                with self.subTest(field=field, fraction=fraction):
                    code, _ = self.compare(fixture(), fixture(
                        anchor_nstates=96, **{field: value + fraction * budget},
                    ), cutoff=True)
                    self.assertEqual(code, expected)

    def test_configurable_budgets_and_small_ope_floor(self):
        self.assertEqual(self.compare(fixture(), fixture(anchor_nstates=96, delta_s=1.58), cutoff=True,
                                     extra=("--atol-dim", "0.03"))[0], 0)
        self.assertEqual(self.compare(fixture(), fixture(anchor_nstates=96, lambda_sprime_k_candidate=0.0001),
                                     cutoff=True, extra=("--rtol-ope", "0"))[0], 0)
        self.assertEqual(self.compare(fixture(), fixture(anchor_nstates=96, lambda_sprime_k_candidate=0.0001),
                                     cutoff=True, extra=("--atol-ope", "0"))[0], 1)

    def test_false_flags_do_not_mean_physical_acceptance_or_numerical_failure(self):
        code, report = self.compare(fixture(), fixture(anchor_nstates=96, generator_fit_accepted="false",
                                                     local_validation_accepted="false"), cutoff=True)
        self.assertEqual(code, 0)
        self.assertTrue(report["cutoff_comparison_passed"])
        self.assertFalse(report["physical_accepted"])
        self.assertFalse(report["cutoff"]["rows"][0]["candidate"]["flags"]["generator_fit_accepted"])

    def test_all_n_rows_compared_independent_of_order(self):
        a = self.write("left.csv", fixture(nm=6), fixture(nm=7))
        b = self.write("right.csv", fixture(nm=7), fixture(nm=6))
        self.assertEqual(self.run_cli("--baseline", a, "--candidate", b)[0], 0)
        b = self.write("right.csv", fixture(nm=7, delta_s=2), fixture(nm=6))
        self.assertEqual(self.run_cli("--baseline", a, "--candidate", b)[0], 1)

    def test_n_set_mismatch_and_duplicate(self):
        a = self.write("left.csv", fixture(nm=6), fixture(nm=7))
        for rows in ((fixture(),), (fixture(nm=6), fixture(nm=6))):
            b = self.write("right.csv", *rows)
            code, report = self.run_cli("--baseline", a, "--candidate", b)
            self.assertEqual(code, 1)
            self.assertFalse(report["regression_passed"])

    def test_missing_empty_and_malformed_inputs(self):
        a = self.write("left.csv", fixture())
        b = self.root / "missing.csv"
        for contents in (None, "", "nm,u1\n", "nm,nm\n6,6\n", "nm,u1\n6,0.197,extra\n"):
            if contents is not None:
                b.write_text(contents, encoding="utf-8")
            code, report = self.run_cli("--baseline", a, "--candidate", b)
            self.assertEqual(code, 1)
            self.assertFalse(report["regression_passed"])
            self.assertTrue(report["regression"]["errors"])

    def test_bad_spectrum_tail_and_invalid_integer(self):
        for changes in ({"k2_spectrum_t2": "0;1;NaN"}, {"k2_spectrum_t2": "0;1;Inf"},
                        {"k2_spectrum_t2": "0;1;"}, {"nm": "6.5"}, {"anchor_nstates": "96.5"}):
            code, report = self.compare(fixture(), fixture(anchor_nstates=96) | changes, cutoff=True)
            self.assertEqual(code, 1)
            self.assertFalse(report["cutoff_comparison_passed"])

    def test_combined_modes_new_output_and_no_overwrite(self):
        a = self.write("generator_ope_comparison.csv", fixture(legacy=True))
        b = self.write("candidate.csv", fixture(scalar_delta_max="Inf"))
        coarse = self.write("coarse.csv", fixture())
        c = self.write("fine.csv", fixture(anchor_nstates=96))
        output = self.root / "audit.json"
        args = ("--baseline", self.root, "--candidate", b, "--coarse", coarse, "--fine", c)
        code, report = self.run_cli(*args, "--output", output)
        self.assertEqual(code, 0)
        self.assertTrue(report["regression_passed"])
        self.assertTrue(report["cutoff_comparison_passed"])
        self.assertEqual(json.loads(output.read_text(encoding="utf-8")), report)
        previous = output.read_bytes()
        self.assertEqual(self.run_cli(*args, "--output", output)[0], 1)
        self.assertEqual(output.read_bytes(), previous)
        original = a.read_bytes()
        self.assertEqual(self.run_cli(*args, "--output", a)[0], 1)
        self.assertEqual(a.read_bytes(), original)

    def test_usage_errors(self):
        for args in ((), ("--baseline", "a"), ("--coarse", "a"),
                     ("--baseline", "a", "--candidate", "b", "--atol-dim", "nan"),
                     ("--coarse", "a", "--fine", "b", "--rtol-ope", "inf"),
                     ("--coarse", "a", "--fine", "b", "--atol-ope", "-1")):
            with self.subTest(args=args), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as raised:
                    audit.main(args)
                self.assertEqual(raised.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
