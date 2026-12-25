import csv
import hashlib
import importlib.util
import tempfile
import unittest
from pathlib import Path

HERE=Path(__file__).resolve().parent
def load(name):
    spec=importlib.util.spec_from_file_location(name,HERE/f"{name}.py")
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module
BUILD=load("build_charged_fg_controls")
VALIDATE=load("validate_charged_fg_manifest")


class ChargedManifestValidatorTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)
        self.control=self.root/"control";self.control.mkdir()
        self.result=self.root/"result"/"charged"/"n6_f_01_02"
        self.tree=self.control/"source_tree_manifest.csv";self.tree.write_text("path,sha256\nx,"+"0"*64+"\n")
        self.generator=self.control/"generator_coefficients.csv"
        with self.generator.open("w",encoding="utf-8",newline="") as stream:
            writer=csv.writer(stream,lineterminator="\n");writer.writerow(("model_id","candidate_index","candidate_name","fitted_coefficient"))
            writer.writerow(("model",1,"density_squared","-1.25"));writer.writerow(("model",2,"symplectic_pair_squared","2.5"))
        self.summary=self.control/"summary.csv"
        fields=("nm","alpha_current","generator_fit_accepted","generator_holdout_gate","generator_nonregression_gate",
                "generator_condition_gate","generator_fit_rank","generator_fit_condition","fidelity_phi_improved",
                "fidelity_t_improved","vacuum_leakage_selected")
        with self.summary.open("w",encoding="utf-8",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=fields,lineterminator="\n");writer.writeheader();writer.writerow({
                "nm":6,"alpha_current":"0.5","generator_fit_accepted":"true","generator_holdout_gate":"true",
                "generator_nonregression_gate":"true","generator_condition_gate":"true","generator_fit_rank":2,
                "generator_fit_condition":100,"fidelity_phi_improved":0.99,"fidelity_t_improved":0.99,
                "vacuum_leakage_selected":0.0001})
        self.runtime=self.root/"runtime";self.runtime.mkdir();(self.runtime/"Project.toml").write_bytes(b"project\n");(self.runtime/"Manifest.toml").write_bytes(b"manifest\n")
        self.source=self.root/"source";(self.source/"dqcp_k_projection").mkdir(parents=True);self.kproj=self.source/"dqcp_k_projection"/"dqcp_k_projection.jl";self.kproj.write_bytes(b"kproj\n")
        self.worker=self.control/"charged_fg_minimal_worker.jl";self.worker.write_bytes(b"worker\n")
        text=BUILD.task_text(6,"F_01_02","a"*40,self.control.as_posix(),(self.root/"result").as_posix(),
            hashlib.sha256(self.tree.read_bytes()).hexdigest(),hashlib.sha256(self.worker.read_bytes()).hexdigest(),
            hashlib.sha256(self.kproj.read_bytes()).hexdigest(),self.generator.as_posix(),hashlib.sha256(self.generator.read_bytes()).hexdigest(),
            self.summary.as_posix(),hashlib.sha256(self.summary.read_bytes()).hexdigest(),{"alpha_current":"0.5"},["-1.25","2.5"])
        text=text.replace((self.control/"source_tree_manifest.csv").as_posix(),self.tree.as_posix())
        text=text.replace(BUILD.RUNTIME,self.runtime.as_posix()).replace((self.control/"source/dqcp_reproduction").as_posix(),self.source.as_posix())
        text=text.replace(BUILD.PROJECT_SHA,hashlib.sha256((self.runtime/"Project.toml").read_bytes()).hexdigest())
        text=text.replace(BUILD.MANIFEST_SHA,hashlib.sha256((self.runtime/"Manifest.toml").read_bytes()).hexdigest())
        self.manifest=self.control/"task.toml";self.manifest.write_text(text,encoding="utf-8",newline="\n")

    def tearDown(self):self.temp.cleanup()

    def args(self):
        return [str(self.manifest),"--expected-result-root",str(self.result),"--expected-threads","4",
                "--expected-source-commit","a"*40,"--expected-runtime-project-root",str(self.runtime),
                "--expected-source-root",str(self.source),"--worker",str(self.worker),"--check-deployment"]

    def test_full_contract_passes(self):self.assertEqual(VALIDATE.main(self.args()),0)

    def test_generator_tamper_fails(self):
        self.generator.write_text(self.generator.read_text().replace("-1.25","-1.24"))
        self.assertEqual(VALIDATE.main(self.args()),2)

    def test_worker_tamper_fails(self):
        self.worker.write_bytes(b"wrong worker\n")
        self.assertEqual(VALIDATE.main(self.args()),2)

    def test_extra_top_level_key_fails(self):
        self.manifest.write_text(self.manifest.read_text()+"\nextra=1\n")
        self.assertEqual(VALIDATE.main(self.args()),2)


if __name__=="__main__":unittest.main()
