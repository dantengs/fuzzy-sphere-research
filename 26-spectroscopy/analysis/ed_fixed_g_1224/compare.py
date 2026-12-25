from pathlib import Path
import csv
D=Path(__file__).resolve().parent
def read(p):
 p=D/p
 return list(csv.DictReader(p.open(encoding="utf-8-sig"),delimiter="\t" if p.suffix==".tsv" else ","))
def save(name,rows):
 with (D/name).open("w",newline="") as f:
  w=csv.DictWriter(f,fieldnames=rows[0]); w.writeheader(); w.writerows(rows)
t={int(x["N"]):x for x in read("../n12a_3888_20261023/out/per_N_scalars.csv")}
raw=read("../paper_tables_ope_spectrum_audit_20261012/all_sizes_spectrum_audit/raw_distinct_levels_Delta_le5p5.csv")
keys=dict(phi=(0,2,0),T=(0,5,0),S=(0,0,1),stress=(2,0,0),C2_9=(0,9,0),C2_14=(0,14,0))
def extract(rows):
 def pick(l,c,k):
  a=[]
  for x in sorted(rows,key=lambda x:float(x["energy"])):
   if int(x.get("L",x.get("ell")) )!=l or abs(float(x.get("C2",x.get("C2_expectation",x.get("c2"))))-c)>1e-4:continue
   e=float(x["energy"])
   if a and e-a[-1]<1e-6:continue
   a.append(e)
   if len(a)==k+1:
    assert float(x.get("H_residual",x.get("h_residual",x.get("max_H"))))<1e-6
    res=x.get("C2_residual",x.get("max_C2"))
    if res: assert float(res)<1e-5
    return e
 e=pick(0,0,0); j=pick(1,3,0)
 return {i:2*(v-e)/(j-e) for i,s in keys.items() if (v:=pick(*s)) is not None}
def tuned(n,i):return float(t[n]["Delta_"+i])
for n in t:
 for i,v in extract([r for r in raw if int(r["N"])==n]).items():
  assert abs(v-tuned(n,i))<1e-7,(n,i)
b=extract(read("n11.tsv"))
print("replicate",max(abs(v-b[i]) for i,v in extract(read("n11_epyc64.tsv")).items()))
a=extract(read("../../ope_route/results/legacy_nm6_g0p9437_levels.csv"))
c=extract(read("../../n12_freeze_pilot_20261001/retry2/receipts/completion/raw_spectrum_h.tsv"))
print(a,b,c)
out=[]
for n,m,s in [(6,10,a),(10,11,b),(11,12,c)]:
 for i,v in s.items():
  x,y=tuned(n,i),tuned(m,i)
  fixed,shift=((tuned(m,i)-v,v-x) if n==6 else (v-x,y-v))
  print(n,i,*[round(z,6) for z in (fixed,shift,y-x)])
  out.append(dict(start=n,end=m,operator="t" if i=="T" else i,g_fixed=t[10 if n==6 else n]["g"],fixed_start=v if n==6 else x,fixed_end=y if n==6 else v,tuned_start=x,tuned_end=y,fixed_change=fixed,coupling_change=shift,total_change=y-x))
save("comparison.csv",out)


for n,s in [(11,b),(12,c)]:
 for i in ("phi","T","S"):
  print(n,i,"T normalized fixed shift",3*s[i]/s["stress"]-3*tuned(n-1,i)/tuned(n-1,"stress"),"S/phi" if i=="S" else "",s[i]/s["phi"]-tuned(n-1,i)/tuned(n-1,"phi"))
scans=read("../../results/local/dqcp_dmrg_20261223/n10cal/audit-0622140/low/ed_scans.csv")
for n in [6,8,10]:
 r=sorted([x for x in scans if int(x["N"])==n],key=lambda x:float(x["g"]))
 for x in r:
  e=float(x["vacuum"]); j=float(x["current"])-e
  assert abs(2*(float(x["S"])-e)/j-float(x["Delta_S"]))<1e-10
  assert abs(2*(float(x["stress"])-e)/j-3-float(x["R"]))<1e-10
 print(n,[(float(r[-1][k])-float(r[0][k]))/(float(r[-1]["g"])-float(r[0]["g"])) for k in ["Delta_S","R"]])
