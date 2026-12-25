"""Validate a weak C2 start and strict restoration against the independently checked pilot."""
from pathlib import Path
from policy import digest, need, read, save

ref = read("small/report.json")
evidence = {}
for name in ("prep6","back6"):
    path = Path(name)/"stress"/"result.json"
    t = read(path)
    i = t["identity"]
    row = t["rows"][-1]
    need(i["N"]==6 and i["g"]==ref["point"]["g"]==row["g"] and i["sector"]==[0,0,4]
         and i["role"]=="stress" and i["plan"]==digest(Path(name)/"plan.json"), "incorrect T point")
    changes = dict(dE=row["energy"][0]-ref["ed"]["stress"]["E"],
                   dSlope=row["slope"][0]-ref["ed"]["stress"]["dE"],L2=row["L2"][0],C2=row["C2"][0])
    if name=="back6":
        need(i["penalty"]==8. and not i["preconditioner"] and i["parent"]=="prep6/stress"
             and abs(changes["dE"])<1e-8 and abs(changes["dSlope"])<1e-6
             and abs(changes["L2"]-6)<1e-7 and abs(changes["C2"])<1e-7,"restored T failed")
    evidence[name] = dict(changes,sha=digest(path),penalty=i["penalty"],transfer=t.get("transfer"))
print("CHECK",evidence)
save("back6/check.json",evidence)
