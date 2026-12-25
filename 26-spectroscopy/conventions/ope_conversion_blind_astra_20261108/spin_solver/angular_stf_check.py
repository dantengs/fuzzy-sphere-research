from pathlib import Path
import sympy as s
import json
x,y,z,t=s.symbols('x y z t',real=True)
rows=[]
for l in range(5):
 k=s.factorial(l)/s.factorial2(2*l-1)
 # Unique axial harmonic projection of z^l, with STF coefficient fixed by tracelessness.
 # Build with undetermined traces rather than using a tensor-normalization table.
 cs=s.symbols('a:'+str(l//2+1))
 r2=x*x+y*y+z*z
 q=s.expand(sum(cs[j]*z**(l-2*j)*r2**j for j in range(l//2+1)))
 lap=s.Poly(s.diff(q,x,2)+s.diff(q,y,2)+s.diff(q,z,2),x,y,z)
 sol=s.solve([cs[0]-1]+lap.coeffs(),cs)
 q=s.expand(q.subs(sol))
 norm2=sum(coef**2*s.prod(s.factorial(i) for i in powers)/s.factorial(l) for powers,coef in s.Poly(q,x,y,z).terms())
 axial=s.expand(q.subs({x:s.sqrt(1-t*t),y:0,z:t}))
 assert s.simplify(norm2-k)==0
 assert s.simplify(axial-k*s.legendre(l,t))==0
 # M = integral dOmega Y_l0(n)^* [lambda e_l0:n^l]/sqrt(4pi)
 A=s.simplify(s.sqrt(2*l+1)/2*s.integrate(s.legendre(l,t)*axial/s.sqrt(norm2),(t,-1,1)))
 assert s.simplify(A-s.sqrt(k/(2*l+1)))==0
 row=dict(spin=l,STF_polynomial=str(q),tensor_norm_squared=str(norm2),moment_M_over_lambda=str(A),f_over_lambda=str(s.sqrt(2*l+1)*A),lambda_over_f=str(1/(s.sqrt(2*l+1)*A)))
 rows.append(row)
 print(row)
(Path(__file__).parent/'angular_stf_checks.json').write_text(json.dumps(rows,indent=2))
