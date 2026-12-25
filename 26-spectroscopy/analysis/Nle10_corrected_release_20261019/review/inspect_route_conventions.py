from acceptance_primitives import ROOT,read
import collections,json
R=ROOT/'results/current/ope';rs=read(R/'routes.csv');look={(r['namespace'],r['channel_key'],r['directed_route_key']):r for r in rs}
out=collections.Counter()
for p in read(R/'route_comparisons.csv'):
    a=look[(p['namespace'],p['channel_key'],p['route_A'])];b=look[(p['namespace'],p['channel_key'],p['route_B'])]
    out[(a['sign_convention'],b['sign_convention'])]+=1
print(json.dumps({' | '.join(k):v for k,v in out.items()},indent=2))
