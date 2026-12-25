"""Synthetic comparator negative tests; explicitly not physical-run evidence."""
import importlib.util
import json
from pathlib import Path
import tempfile

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ope_compare", HERE / "compare_projected_ope.py")
compare = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compare)


def run_tests():
    tests = []
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        root = Path(tmp)
        identity = root / "identity.toml"
        identity.write_text('source_L=0\ntarget_L=0\nsource_sha="abc"\ntarget_sha="abc"\nsource_selected_indices=[1,2]\ntarget_selected_indices=[1,2]\n')
        gamma = root / "Gamma.csv"
        gamma.write_text("row,column,real,imag\n1,1,0,0\n1,2,2,1\n2,1,2,-1\n2,2,3,0\n")
        content = 'status="actual_production_array_subspace_projector_equivalence_pass"\n'
        for threshold in (.05, .1, .25, .5):
            for cas, index, energy, sign in ((0, 1, 0., -1), (2, 2, 1., 1)):
                content += f'''[[projection_channels]]
L=0
C2={cas}
threshold={threshold}
source_sha="abc"
source_indices=[{index}]
reference_Q=[[1.0]]
optimized_Q=[[{sign}.0]]
reference_energies=[{energy}]
optimized_energies=[{energy}]
'''
        report = root / "comparison.toml"
        l0content = content
        content += content.split('\n', 1)[1].replace('L=0\n', 'L=2\n').replace('source_sha="abc"', 'source_sha="abc2"')
        report.write_text(content)
        args = (report, gamma, identity, compare.sha(gamma), compare.sha(identity))
        result = compare.run(*args)
        assert result["status"] == "fresh_Q_contraction_on_pinned_Gamma_pass"
        assert max(r["maximum_signed_amplitude_error"] for r in result["results"]) < 1e-12
        tests.append(dict(name="independent_source_signs_and_complex_Gamma", status="pass"))
        normfile = root / "normalization.json"
        normfile.write_text(json.dumps(result))
        identity2 = root / "identity2.toml"
        identity2.write_text('source_L=0\ntarget_L=2\nsource_eig_sha="abc"\ntarget_eig_sha="abc2"\nsource_original_indices=[1,2]\ntarget_original_indices=[1,2]\n')
        tensor = compare.run(report, gamma, identity2, compare.sha(gamma), compare.sha(identity2), normfile)
        assert tensor["target_L"] == 2
        assert max(r["maximum_signed_amplitude_error"] for r in tensor["results"]) < 1e-12
        tests.append(dict(name="distinct_L2_target_gauge_and_Gamma0_normalization", status="pass"))

        def reject(name, thunk):
            try:
                thunk()
            except (ValueError, KeyError, IndexError):
                tests.append(dict(name=name, status="rejected"))
                return
            raise AssertionError("Bad input accepted: "+name)

        reject("wrong_Gamma_pin", lambda: compare.run(report, gamma, identity, "0"*64, compare.sha(identity)))
        reject("wrong_identity_pin", lambda: compare.run(report, gamma, identity, compare.sha(gamma), "0"*64))
        reject("missing_tensor_normalization", lambda: compare.run(report, gamma, identity2, compare.sha(gamma), compare.sha(identity2)))
        report.write_text(content.replace('source_sha="abc"', 'source_sha="def"'))
        reject("wrong_eigenvector_gauge", lambda: compare.run(*args))
        report.write_text(content.replace('source_indices=[2]', 'source_indices=[3]'))
        reject("incomplete_Gamma_source_coverage", lambda: compare.run(*args))
        report.write_text(content.replace('optimized_Q=[[-1.0]]', 'optimized_Q=[[2.0]]'))
        reject("nonnormalized_Q", lambda: compare.run(*args))
    result = dict(status="synthetic_comparator_tests_pass", physics_acceptance=False, tests=tests,
                  comparator_sha256=compare.sha(HERE / "compare_projected_ope.py"), test_sha256=compare.sha(__file__))
    output = HERE / "ope_comparator_negative_tests_v3.json"
    with output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    run_tests()
