"""Synthetic cross-table tests. No public, private or actual measurement inputs."""
from copy import deepcopy
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from first.reader import tabulate, d, verify, require
import production_fixture


def mock():
    direct = production_fixture.build()["direct"]
    direct["original_comparison"] = dict(estimates=deepcopy(direct["estimates"]))
    for job in ("dmain","drep"):
        estimates = {k:item[job] for k,item in direct["estimates"].items()}
        info = direct["diagnostics"][job]
        info["unit"] = 23
        for k,p in estimates.items():
            direct["original_comparison"]["estimates"][k][job]["status"] = p["original_status"]
        for key,objects in info["roots"].items():
            if objects:
                a = estimates[key]
                value = a["value"]+(estimates[a["vacuum"]]["value"] if a["vacuum"] else 0.)
                objects[0]["energy"] = {"value":value}
                if len(objects)==2:
                    objects[1]["energy"] = {"value":value+(estimates["S2"]["value"] if key=="vac2" else 1.)}
    first = dict(schema="so3-first/1",label="first12",n=12,g=1,
                 roots=dict(vac1=[6.],vac2=[4.,9.],J1=[7.],J2=[],phi1=[8.],phi2=[7.,8.],T1=[7.5]),
                 moments=dict(vac=[1.,0.,1.,1.,0.],phi=[1.,0.,1.,1.,0.],J=[1.,1.,1.,1.,1.],T=[1.,0.]),
                 ranks=dict(vac1=1,vac2=2,J1=1,J2=1,phi1=1,phi2=2,T1=1),
                 offsets=dict(J1=1.,phi1=2.,J2=None,phi2=3.,S2=5.,T1=1.5))
    return first,direct


def run():
    first,direct = mock()
    data = tabulate(first,direct)
    md,table = data["comparison.md"],data["comparison.csv"]
    rejected = []

    def reject(name, a=first, b=direct, m=md, t=table):
        try:
            verify(a,b,t,m)
        except ValueError:
            rejected.append(name)
        else:
            raise ValueError("accepted synthetic substitution")
    reject("ordered label", m=md.replace("S 两根差".encode(),b"wrong"))
    reject("CSV deleted",t=b"")
    reject("MC error",m=md.replace(" ± ".encode(),b" + ",1))
    reject("empty cell",m=md.replace("—".encode(),b"0",1))
    reject("another N",a=dict(first,n=4))
    for key in ("J2","T1","S2"):
        reject(key+" offset",a=dict(first,offsets=dict(first["offsets"],**{key:-1.})))
    reject("rank",a=dict(first,ranks=dict(first["ranks"],J2=2)))
    for job in ("dmain","drep"):
        copy = deepcopy(direct)
        copy["estimates"]["vac2"][job]["se"] = 0.125
        reject(job+" se",b=copy)
        copy = deepcopy(direct)
        copy["diagnostics"][job]["roots"]["vac2"][0]["energy"]["value"] = 8.
        reject(job+" energy",b=copy)
    require(len(rejected)==13)
    return dict(synthetic=True, tables={k:d.sha(v) for k,v in data.items()}, rejected=rejected,
                pins={p:d.sha((HERE/p).read_bytes()) for p in
                      ("reader.py","check_table.py","test_table.py","../production_fixture.py")})


if __name__ == "__main__":
    result = run()
    p = HERE/"table_evidence.json"
    if p.exists():
        require(result == d.read(p))
    else:
        d.write(p,result)
    print("SYNTHETIC COMPARISON VERIFICATION OK")
