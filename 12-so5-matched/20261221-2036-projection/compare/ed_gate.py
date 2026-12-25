"""Compute only the prespecified exact gate, reveal no truth or prediction values."""
import json,sys
from pathlib import Path

def evaluate(plan,truth,pred):
    gates={}
    for name in plan["apply"]:
        gap="gap" if name!="ratio" else "ratio"
        goal=truth[name if name!="ratio" else "Delta"]
        vals=[]
        for key in "abc":
            v=pred[key][name]
            gates[key+"_"+name+"_shape"]=v["accepted"]
            val=v[gap]
            vals.append(val)
            gates[key+"_"+name+"_accuracy"]=val is not None and abs(val/goal-1)<=plan["relative_vs_eigenvalue"]
        for key,i in (("depth",1),("step",2)):
            gates[name+"_"+key]=vals[i] is not None and vals[0] is not None and abs(vals[i]/vals[0]-1)<=plan["relative_"+key]
    return dict(passed=all(gates.values()),checks=gates)

if __name__=="__main__":
    plan,source,folder,out=map(Path,sys.argv[1:5])
    info=json.loads(plan.read_text())["exact_gate"]
    truth=json.loads((source/"continuum/truth.json").read_text())
    pred={key:json.loads((folder/(key+".json")).read_text()) for key in "abc"}
    data=evaluate(info,truth,pred)
    with out.open("x") as w:json.dump(data,w,indent=2)
    print("ED_GATE",data["passed"],"FAILED",[k for k,v in data["checks"].items() if not v])
