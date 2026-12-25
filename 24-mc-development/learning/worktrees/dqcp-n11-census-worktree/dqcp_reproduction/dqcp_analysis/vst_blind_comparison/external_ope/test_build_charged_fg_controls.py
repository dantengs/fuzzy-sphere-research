import importlib.util
import hashlib
import tomllib
import unittest
from pathlib import Path

HERE=Path(__file__).resolve().parent
SPEC=importlib.util.spec_from_file_location("charged_controls",HERE/"build_charged_fg_controls.py")
MOD=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(MOD)
VALIDATOR_SPEC=importlib.util.spec_from_file_location("charged_validator",HERE/"validate_charged_fg_manifest.py")
VALIDATOR=importlib.util.module_from_spec(VALIDATOR_SPEC);VALIDATOR_SPEC.loader.exec_module(VALIDATOR)


class ChargedControlBuilderTests(unittest.TestCase):
    def test_remote_generator_path_is_distinct_from_local_coefficient_read(self):
        remote="/nfs/control/inputs/n6/generator_coefficients.csv"
        text=MOD.task_text(6,"F_01_02","a"*40,"/nfs/control","/nfs/result",
            "b"*64,"c"*64,"d"*64,remote,"e"*64,"/nfs/control/inputs/n6/summary.csv",
            "f"*64,{"alpha_current":"0.5"},["-1.25","2.5"])
        manifest=tomllib.loads(text)
        self.assertEqual(manifest["generator"]["source_csv"],remote)
        self.assertEqual(manifest["generator"]["coefficients"],[-1.25,2.5])
        self.assertEqual(set(manifest["generator"]),VALIDATOR.GENERATOR_REQUIRED)
        self.assertEqual(manifest["result_root"],"/nfs/result/charged/n6_f_01_02")
        self.assertEqual(manifest["deployment"]["source_root"],"/nfs/control/source/dqcp_reproduction")
        identity=("source_nstates=24;target_nstates=36;nested_target_nstates=24;"
                  "eig_tol=1e-10;ncv=80;threads=4;endpoint_pair=F_01_02")
        self.assertEqual(manifest["generator"]["source_gates"]["solver_identity_sha256"],
                         hashlib.sha256(identity.encode()).hexdigest())
        candidate="density_squared:StoreComps(density'*density):L1\nsymplectic_pair_squared:StoreComps(pairing'*pairing):L1"
        generator=(f"coefficients=-1.25,2.5;source={'e'*64};summary={'f'*64};"
                   f"candidate={hashlib.sha256(candidate.encode()).hexdigest()};alpha=0.5")
        self.assertEqual(manifest["generator_contract_sha256"],
                         hashlib.sha256(generator.encode()).hexdigest())


if __name__=="__main__": unittest.main()
