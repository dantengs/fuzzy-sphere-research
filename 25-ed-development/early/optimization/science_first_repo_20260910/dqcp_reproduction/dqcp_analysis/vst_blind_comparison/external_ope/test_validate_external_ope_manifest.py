import hashlib
import tempfile
import unittest
from pathlib import Path

import validate_external_ope_manifest as subject


class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.cache = self.root / "cache.jls"
        self.cache.write_bytes(b"synthetic cache")
        self.output = self.root / "new-output"

    def tearDown(self):
        self.temp.cleanup()

    def manifest_text(self, source_commit="a" * 40, protocol="dqcp-vst-blind-comparison/v1"):
        digest = hashlib.sha256(self.cache.read_bytes()).hexdigest()
        return f'''protocol_id = "{protocol}"
model_id = "so5_dqcp_sp4_half_filled"
nm = 9
source_commit = "{source_commit}"
cache_bundle = "dqcp-full-spectrum-kk/v1"
endpoint_sector_pair = "zero-zero"
operator_contract_sha256 = "{'c' * 64}"
projection_contract_sha256 = "{'d' * 64}"
source_tree_sha256 = "{'2' * 64}"
result_root = "{self.output.as_posix()}"

[solver]
nstates = 0
eig_tol = 1e-10
ncv = 0
threads = 1

[deployment]
runtime_project_root = "/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project"
source_root = "/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/source"
project_toml_sha256 = "{'e' * 64}"
project_manifest_sha256 = "{'f' * 64}"
kproj_source_sha256 = "{'1' * 64}"

[[cache_files]]
path = "{self.cache.as_posix()}"
sha256 = "{digest}"
basis_sha256 = "{'b' * 64}"
'''

    def test_good_manifest_and_hash_pass(self):
        manifest = self.root / "task.toml"; manifest.write_text(self.manifest_text(), encoding="utf-8")
        self.assertEqual(subject.main([str(manifest), "--check-files", "--expected-result-root", str(self.output)]), 0)

    def test_existing_output_and_bad_protocol_fail(self):
        self.output.mkdir()
        manifest = self.root / "task.toml"; manifest.write_text(self.manifest_text(protocol="wrong"), encoding="utf-8")
        self.assertEqual(subject.main([str(manifest), "--expected-result-root", str(self.output)]), 2)


if __name__ == "__main__":
    unittest.main()
