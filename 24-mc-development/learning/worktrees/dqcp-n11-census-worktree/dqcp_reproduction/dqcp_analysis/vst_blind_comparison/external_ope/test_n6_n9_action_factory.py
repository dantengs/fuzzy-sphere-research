import hashlib
import re
import unittest
from pathlib import Path

HERE=Path(__file__).resolve().parent
FACTORY=(HERE/"n6_n9_action_factory.jl").read_text(encoding="utf-8")
ADAPTER=(HERE/"n6_n9_cached_scientific_adapter.jl").read_text(encoding="utf-8")


class N6N9FactorySourceTests(unittest.TestCase):
    def test_no_bootstrap_or_target_value_reader(self):
        lowered=FACTORY.lower()
        for token in ("bootstrap_path","bootstrap.csv","target_value","target_dimension"):
            self.assertNotIn(token,lowered)
        self.assertNotIn("nearest", lowered)
        self.assertNotIn("csv.read", lowered)

    def test_all_external_legs_and_actions_are_projected_or_typed(self):
        for role in ('"vacuum"','"S"','"stress"','"T_G"','"T_F"','"V"'):
            self.assertIn(role, FACTORY)
        for token in ("Operator(b0,bf", "Operator(b0,bg", "Operator(b0,bv",
                      "Operator(bf,bv", "tensor_probe_applies=probes",
                      "stt_permutation_values=(measured.stt_perm_f,measured.stt_perm_g)"):
            self.assertIn(token, FACTORY)

    def test_factory_hash_is_manifest_bound(self):
        self.assertIn('lowercase(String(m["operator_contract_sha256"]))==actions.source_sha', FACTORY)
        self.assertIn('basis_contract_hash(nm,payload_labels(p))==String(entry["basis_sha256"])', ADAPTER)
        self.assertRegex(hashlib.sha256(FACTORY.encode()).hexdigest(), r"^[0-9a-f]{64}$")

    def test_only_exact_parity_controls_are_structural(self):
        ids=set(re.findall(r'structural\("(lambda_[A-Z]+)"', FACTORY))
        self.assertEqual(ids,{"lambda_VVV","lambda_VSS","lambda_VST","lambda_VTT"})
        self.assertIn('id="lambda_SST",value=sst',FACTORY)


if __name__=="__main__": unittest.main()
