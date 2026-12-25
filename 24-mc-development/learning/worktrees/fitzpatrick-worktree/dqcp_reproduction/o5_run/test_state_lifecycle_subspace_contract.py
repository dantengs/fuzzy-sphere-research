"""Text-only contract checks for the generic full-point lifecycle comparator."""

from pathlib import Path
import re
import unittest


SOURCE = Path(__file__).with_name("compare_fitzpatrick_state_lifecycle_subspaces.jl")


class StateLifecycleSubspaceContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = SOURCE.read_text(encoding="utf-8")

    def test_cli_and_exact_sector_count_map(self):
        self.assertIn(
            "REFERENCE_CACHE CANDIDATE_CACHE N SECTOR_TAG STATE_COUNT OUTPUT.toml",
            self.text,
        )
        self.assertIn("length(args) == 6", self.text)
        expected = {
            "00p": (0, 0, 0, 1, 24), "00m": (0, 0, 0, -1, 64),
            "10p": (1, 0, 1, 1, 24), "10m": (1, 0, 1, -1, 48),
            "20p": (2, 0, 0, 1, 24), "20m": (2, 0, 0, -1, 48),
            "11m": (1, 1, 0, -1, 24),
        }
        for tag, (q1, q2, parity, ry, count) in expected.items():
            pattern = (rf'"{tag}"\s*=>\s*\(q1={q1}, q2={q2}, '
                       rf'parity={parity}, ry={ry}, count={count}\)')
            self.assertRegex(self.text, pattern)
        self.assertIn("count == SECTOR_SPECS[sector_tag].count", self.text)
        self.assertIn("nm in (6, 7)", self.text)

    def test_exact_cache_and_physics_contract(self):
        for token in (
            "const LIFECYCLE_EIG_TOL = 1e-8", "opts = (nstates=count, eig_tol=LIFECYCLE_EIG_TOL, ncv=0)",
            "const LIFECYCLE_POINT = (u1=0.197, h1=-0.0985)",
            "source-validated eigencache labels",
        ):
            self.assertIn(token, self.text)

    def test_source_aware_cache_loading_and_basis_alignment(self):
        for token in (
            "FITZPATRICK_REFERENCE_GENERATOR", "FITZPATRICK_CANDIDATE_GENERATOR",
            "module ReferenceRuntime", "module CandidateRuntime",
            "basis_coordinate_alignment", "align_candidate_levels",
            "candidate_index_for_reference", "max_phase_norm_defect",
        ):
            self.assertIn(token, self.text)
        self.assertIn("ReferenceRuntime, reference_root", self.text)
        self.assertIn("CandidateRuntime, candidate_root", self.text)

    def test_required_tolerances_and_boundary_disclaimer(self):
        self.assertRegex(self.text, r"ENERGY_CLUSTER_TOL\s*=\s*max\(1e-11, min\(1e-8, 0\.1 \* LIFECYCLE_EIG_TOL\)\)")
        for token in (
            "const LABEL_TOL = 1e-7", "const PRINCIPAL_SINE_TOL = 1e-6",
            "const RESIDUAL_TOL = 1e-5", "const GRAM_DEFECT_TOL = 1e-6",
            '"cutoff_boundary_proven" => false',
            '"cutoff_boundary_reason" => "exact-requested-cache-has-no-oversolve-tail"',
            '"physical_accepted" => false', '"all_stored_states_compared" => true',
        ):
            self.assertIn(token, self.text)

    def test_compares_qr_subspaces_not_vector_columns(self):
        self.assertIn("qref = qr(hcat", self.text)
        self.assertIn("qcand = qr(hcat", self.text)
        self.assertIn("svdvals(adjoint(qref) * qcand)", self.text)
        self.assertIn("projector_frobenius_norm", self.text)
        self.assertIn("joint-full-diameter-from-cluster-minimum", self.text)
        self.assertIn("match_labels", self.text)
        self.assertNotRegex(self.text, r"reference\s*\[[^]]+\]\.state\s*==\s*candidate\s*\[")
        self.assertNotIn("isapprox(reference[index].state, candidate[index].state", self.text)

    def test_reports_gram_and_fail_closed_publication(self):
        for token in (
            "function gram_metrics", "reference_global_gram_defect_operator_norm",
            "candidate_global_gram_defect_operator_norm", "max_block_gram_defect_operator_norm",
            "Base.Filesystem.hardlink", ".complete.sha256", "refusing to replace existing output",
        ):
            self.assertIn(token, self.text)


if __name__ == "__main__":
    unittest.main()
