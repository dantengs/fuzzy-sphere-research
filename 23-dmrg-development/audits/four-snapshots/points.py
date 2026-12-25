import csv, math,sys
def point(p,j,t):
 v,s,c,u = [float(x[k]) for x,k in ((p,'energy'),(p,'energy_S'),(j,'energy'),(t,'energy'))]
 dv,ds,dc,du = [float(x[k]) for x,k in ((p,'slope'),(p,'slope_S'),(j,'slope'),(t,'slope'))]
 gap=c-v
 f,df=v-3*c+2*u,dv-3*dc+2*du
 r=f/gap
 delta=2*(s-v)/gap
 return [float(p['g']),f,df,r,(df-r*(dc-dv))/gap,delta,(2*(ds-dv)-delta*(dc-dv))/gap]
if __name__=='__main__':
 d={(r["phase"],r["role"]):r for r in csv.DictReader(open(sys.argv[1]))}
 for i in "123":
  a,b,c="scan"+i,"ab"+i,"ref"+i
  for u,v in ((a,a),(a,b),(c,b)):
   if (u,'pair') not in d or (v,'stress') not in d: continue
   p,j,t=d[u,"pair"],d[v,"current"],d[v,"stress"]
   print(u,v,'stable',*[x['stable'][0] for x in (p,j,t)],'F dF R dR S dS',*[round(x,9) for x in point(p,j,t)[1:]])
   if u!=a:
    print('new pair',p['M'],p['same_dE'],p['same_dSlope'],'E0/S changes vs prev',*[float(p[k])-float(d[a,'pair'][k]) for k in ('energy','energy_S','slope','slope_S')])
