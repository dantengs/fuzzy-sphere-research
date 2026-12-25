"""Regression of the focused profile-envelope extremum-search correction.

The independent reference uses another basis and a dense profile check.
This script does not modify inputs/protocol or perform final classification.
"""
from pathlib import Path
import hashlib
import json
import time
import numpy as np
from free_power import fit_free

HERE=Path(__file__).resolve().parent


def main():
    start=time.perf_counter()
    source=HERE/"inputs.json"
    protocol=HERE/"protocol.json"
    before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (source,protocol)}
    data={s["id"]:s for s in json.loads(source.read_text(encoding="utf-8-sig"))["series"]}
    reference=HERE/"independent_final_review.json"
    checks=json.loads(reference.read_text(encoding="utf-8-sig"))["profile_checks"]
    rows=[]
    for check in checks:
        s=data[check["id"]]
        idx=[i for i,n in enumerate(s["ns"]) if n>=check["start"]]
        r=fit_free([s["ns"][i] for i in idx],[s["y"][i] for i in idx],check["model"],
                   eps=[s["eps"][i] for i in idx],profile=True)
        new=np.asarray(r["a_envelope"],float)
        expected=np.asarray(check["independent_envelope"],float)
        error=float(np.max(abs(new-expected)))
        assert error<2e-9,(check["id"],check["model"],check["start"],new,expected,error)
        rows.append(dict(id=check["id"],kind=check["model"],start=check["start"],
                         Ns=r["ns"],p=r["p"],a=r["a"],SSE=r["SSE"],
                         RMSE_limit=r["profile"]["RMSE_limit"],RSS_limit=r["profile"]["RSS_limit"],
                         old_envelope=check["stored_envelope"],new_envelope=new.tolist(),
                         independent_envelope=expected.tolist(),max_absolute_difference=error,
                         cell_searches=r["profile"]["a_envelope_diagnostics"]["extremum_cell_searches"],passed=True))
    after={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (source,protocol)}
    assert before==after
    result=dict(schema="profile-envelope-endpoint-cell-correction-v1",passed=True,
                scope="Numerical extrema-search correction only; model and deterministic RMS criterion unchanged.",
                engine_sha256=hashlib.sha256((HERE/"free_power.py").read_bytes()).hexdigest(),
                independent_review_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
                frozen_file_hashes_unchanged=before,checks=rows,checks_passed=len(rows),
                maximum_absolute_envelope_difference=max(r["max_absolute_difference"] for r in rows),
                elapsed_seconds=time.perf_counter()-start)
    out=HERE/"profile_envelope_correction_checks.json"
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in result.items() if k!="checks"},ensure_ascii=False,indent=2))


if __name__=="__main__":main()
