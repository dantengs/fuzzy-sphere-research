"""Small exported data format. Importing this module performs no computation."""
import csv
from io import StringIO
import json
import zipfile


def encode(value):
    return (json.dumps(value,ensure_ascii=True,allow_nan=False,
                       sort_keys=True,separators=(",",":"))+"\n").encode("ascii")


def estimates(items):
    """One row per N, metric cut and depth. All rows are conditional."""
    body=StringIO(newline="")
    w=csv.writer(body,lineterminator="\n")
    w.writerow(("N depth cut vacuum s j t DeltaS_J DeltaS_T ratio "
                "rank_S rank_J rank_T r2_0 r2_S r2_J r2_T "
                "r0_over_s rS_over_s rJ_over_j rT_over_t flags").split())
    for n,studies in items:
        for case in studies:
            for i,r in enumerate(case["estimates"]):
                if r["n"]!=n or r["depth"]!=i+1 or r["cut"]!=case["cut"]:
                    raise ValueError("inconsistent estimator keys")
                ranks=[case["channels"][k][i]["rank"] for k in "SJT"]
                signed=[]
                widths=[]
                for key,index in (("S",0),("S",1),("J",0),("T",0)):
                    roots=case["channels"][key][i]["roots"]
                    mode=roots[index] if index<len(roots) else {}
                    signed.append(mode.get("width_sq"))
                    width=mode.get("width")
                    gap=r[key.lower()]
                    widths.append(width/gap if width is not None and gap is not None and gap>0 else None)
                w.writerow([n,i+1,r["cut"],*[r[k] for k in (
                    "vacuum","s","j","t","DeltaS_J","DeltaS_T","ratio")],
                    *ranks,*signed,*widths,"|".join(r["flags"])])
    return body.getvalue().encode("utf-8-sig")


def write_zip(out,files):
    with zipfile.ZipFile(out,"x") as z:
        for name,payload in sorted(files.items()):
            info=zipfile.ZipInfo(name,(1980,1,1,0,0,0))
            info.external_attr=0o100644<<16
            info.create_system=3
            z.writestr(info,payload,compress_type=zipfile.ZIP_DEFLATED,compresslevel=6)
