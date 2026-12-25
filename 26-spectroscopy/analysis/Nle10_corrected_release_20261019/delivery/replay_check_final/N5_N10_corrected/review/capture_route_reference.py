from acceptance_primitives import ROOT,HERE,read
import json
R=ROOT/'results/current/ope';rs=read(R/'routes.csv');look={(r['namespace'],r['channel_key'],r['directed_route_key']):r for r in rs}
ps=read(R/'route_comparisons.csv');out=[]
for p in ps:
    a=look[(p['namespace'],p['channel_key'],p['route_A'])];b=look[(p['namespace'],p['channel_key'],p['route_B'])]
    if a['route']!=b['route']:out.append(p)
(HERE/'cross_insertion_before_clarification.json').write_text(json.dumps(out,indent=2),encoding='utf8')
print(len(out))
