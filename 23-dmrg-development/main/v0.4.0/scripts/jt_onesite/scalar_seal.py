"""Derive immutable checkpoint names and digest pairs. Do not export any QR values."""
from policy import HERE,need,order,read,save
from trial import files_of,hashdata
from warm_report import OUT,read_all

INDEX=HERE/"scalar_inputs.json"


def seals(checked):
    result={}
    for record in checked:
        rev=record["revision"]
        n,tag,job=rev["N"],rev["tag"],record["job"]
        raw=(OUT/f"{tag}-{job}.tar.gz").read_bytes()
        need(hashdata(raw)==record["receipt_sha256"],"changed source")
        data=files_of(raw)
        runs={run:dict(strict=hashdata(data[f"runs/{run}/strict.json"]),
                       manifest=record["tracks"][run]["rounds"][-1]["manifest"])
              for run in order(n,"s1")}
        result[str(n)]=dict(tag=tag,job=job,receipt=hashdata(raw),runs=runs)
    return result


if __name__=="__main__":
    result=seals(read_all())
    if not INDEX.exists():
        save(INDEX,result)
    need(read(INDEX)==result,"checkpoint index mismatch")
