from pathlib import Path
import sympy as s
import json
rows=[]
d=s.Rational(1,2)
for l in range(5):
 # J_l(e)=sum_k q_k (e.P)^k A (e.P)^(l-k) B, e.e=0.
 # K J=0 gives this recursion; choose q_0=1.
 q=[s.Integer(1)]
 for k in range(l):
  q.append(s.factor(-q[-1]*(l-k)*(d+l-k-1)/((k+1)*(d+k))))
 # Independent A and B derivative states of unequal levels are orthogonal.
 # Null-polarization descendant norm follows from [K_mu,P_nu].
 norm=s.factor(sum(q[k]**2*2**l*s.factorial(k)*s.rf(d,k)*s.factorial(l-k)*s.rf(d,l-k) for k in range(l+1)))
 # Wick derivative contraction gives 2^l (d)_l times the usual spin-l V tensor.
 wick=s.factor(2**l*s.rf(d,l))
 a=s.factor(wick**2/norm)
 rows.append(dict(spin=l,primary_coefficients=[str(v) for v in q],STF_two_point_normalization=str(norm),Wick_three_point_numerator=str(wick),unit_STF_lambda_squared=str(a)))
 print(rows[-1])
(Path(__file__).parent/'free_primary_stf_checks.json').write_text(json.dumps(rows,indent=2))
