"""Independent Wolfram Schur characters vs Julia exterior-power weight counting."""
import json
from pathlib import Path
import tomllib

here = Path(__file__).resolve().parent
rows = json.loads((here / "algebra_results.json").read_text(encoding="utf-8"))["rows"]
previous = here.parent / "so5_reduced_20260921"
files = [*previous.glob("local_dimensions/dimensions_N*.toml"),
         *previous.glob("cluster_dimensions/dimensions_N*.toml"),
         *here.glob("extra_dimensions/dimensions_N*.toml")]
checks = []
for path in files:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    n = data["N"]
    expected = {r["L"]: r["multiplicity"] for r in data["all_irreps"]
                if r["highest_weight"] == [0, 0]}
    for ell in range(n*n//2+1):
        actual = sum(r["multiplicities_by_L"][ell] for r in rows if r["N"] == n)
        assert actual == expected.get(ell, 0), (n, ell, actual, expected.get(ell, 0))
        checks.append({"N": n, "L": ell, "multiplicity": actual})
result = {"status": "PASS_EXACT_CROSS_METHOD", "checked_N": sorted({r["N"] for r in checks}),
          "checked_L_slices": len(checks), "results": checks}
(here / "character_comparison.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
print(result["status"], result["checked_N"], len(checks))
