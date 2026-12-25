from pathlib import Path
import csv,json
import sympy as s
OUT=Path(__file__).parent
checks=json.loads((OUT/'group_projector_checks.json').read_text())
dims={'s':1,'v':5,'t':14}
legacy={('vv',1):'S',('vv',10):'A',('vv',14):'T',('vt',5):'V',('vt',30):'50',('vt',35):'64',('tt',1):'S',('tt',10):'A',('tt',14):'T',('tt',35):'S84',('tt',55):'S105',('tt',81):'175',('ss',1):'S',('sv',5):'V',('st',14):'T'}
rows=[]
for pair in ['vv','ss','tt','sv','st','vt']:
 for rep in checks[pair]:
  dr=rep['dimension']; da,db=map(dims.get,pair)
  g=(s.Rational(dr,da*db))**s.Rational(1,4)
  for ell in range(5):
   parity=rep['exchange']; allowed=parity is None or (-1)**ell==parity
   kappa=s.factorial(ell)/s.factorial2(2*ell-1)
   spin=s.sqrt(1/kappa)
   total=s.simplify(g*spin)
   rows.append({'channel':f'{pair}->{dr}','fixed_crossing_rep_label':legacy[pair,dr],'d_a':da,'d_b':db,'d_R':dr,'C2_standard':rep['C2_standard'],'ell':ell,'allowed':allowed,'Bose_exchange':parity if parity is not None else 'mixed','group_exact':str(g),'group_numeric':float(g),'spin_h_to_STF_exact':str(spin),'spin_h_to_STF_numeric':float(spin),'spin_STF_to_solver_exact':'1','total_STF_to_solver_exact':str(g) if allowed else 'FORBIDDEN','total_STF_to_solver_numeric':float(g) if allowed else '','total_h_to_solver_exact':str(total) if allowed else 'FORBIDDEN','total_h_to_solver_numeric':float(total) if allowed else '', 'formal_product_exact':str(total),'orientation':'magnitude only; fixed CG ordering and phase required for signed use'})
with (OUT/'independent_conversion_15x5.csv').open('w',newline='',encoding='utf-8') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('rows',len(rows),'allowed',sum(r['allowed'] for r in rows))
ratios=[]
# Five independent external scalar amplitudes. All external operators have ell=0.
for name,pair,dr in [('vvs_vv_route','vv',1),('vvs_sv_route','sv',5),('vvt_vv_route','vv',14),('vvt_tv_route','vt',5),('sss','ss',1),('stt_tt_route','tt',1),('stt_st_route','st',14),('ttt','tt',14)]:
 g=s.Rational(dr,dims[pair[0]]*dims[pair[1]])**s.Rational(1,4)
 ratios.append({'coupling_route':name,'group_exact':str(g),'group_numeric':float(g)})
(OUT/'external_scalar_routes.json').write_text(json.dumps(ratios,indent=2))

