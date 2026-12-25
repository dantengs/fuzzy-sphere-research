from pathlib import Path
import re, json, hashlib
import mpmath as mp
mp.mp.dps=90
root=Path(r'C:/Users/researcher/AppData/Local/Temp/claude/e48952c580e29cc9/718122d8-89fb-41df-8e10-d98ffaa74c34/scratchpad/indep_conv/work/blocks')
out=Path(__file__).parent
rstar=3-2*mp.sqrt(2)
rawzero=(root/'FSvvvv_FSssvv_FSttvv_FSssss_FSsstt_FStttt-L0.m').read_text()
firstpoly=rawzero.split('->',1)[1].split(',\n zzbDerivF',1)[0]
kappa_eff=max(int(q) for q in re.findall(r'x\^(\d+)',firstpoly))
assert kappa_eff==12, kappa_eff
# Collinear SL(2) primaries from triangular expansion, not an OPE table.
# t^(1/2) = sum_l c_l t^(l+1/2) 2F1(l+1/2,l+1/2;2l+1;t).
c=[]
for l in range(53):
    c.append((mp.mpf(1) if l==0 else mp.mpf(0))-sum(c[j]*mp.rf(j+mp.mpf('.5'),l-j)**2/(mp.rf(2*j+1,l-j)*mp.factorial(l-j)) for j in range(l)))
a=[(-2)**l*c[l] for l in range(53)]
blocks={}
for l in range(53):
    raw=(root/f'FSvvvv_FSssvv_FSttvv_FSssss_FSsstt_FStttt-L{l}.m').read_text()
    rules=re.findall(r'zzbDerivF\[FSvvvv\]\[\d+\]\[(\d+),(\d+)\] ->\s*([+-]?[0-9.]+)',raw)
    poles=[1-l-n for n in range(2,kappa_eff+1,2)]+[mp.mpf('1.5')-n for n in range(1,kappa_eff//2+1)]+[l+2-n for n in range(2,min(l,kappa_eff)+1,2)]
    pref=(4*rstar)**(l+1)/mp.fprod(l+1-p for p in poles)
    blocks[l]={(int(m),int(n)):mp.mpf(k)*pref for m,n,k in rules}
# Infer convolution exponent from the identity Delta=0 in spin-zero raw file.
# This uses no free-correlator fit and no old generation metadata.
raw0=(root/'FSvvvv_FSssvv_FSttvv_FSssss_FSsstt_FStttt-L0.m').read_text()
rules0=re.findall(r'zzbDerivF\[FSvvvv\]\[0\]\[(\d+),(\d+)\] ->(.*?)(?=,\s*zzbDerivF|\}\s*$)',raw0,re.S)
identity={}
for m,n,poly in rules0:
 terms=re.findall(r'([+-]?\s*[0-9]+\.[0-9]+)(?:\*x(?:\^(\d+))?)?',poly)
 val=mp.fsum(mp.mpf(num.replace(' ', '').replace('\n','').replace('\r',''))*(-1)**(int(power) if power else 0) for num,power in terms)
 poles=[1-k for k in range(2,kappa_eff+1,2)]+[mp.mpf('1.5')-k for k in range(1,kappa_eff//2+1)]
 identity[int(m),int(n)]=val/mp.fprod(-p for p in poles)
conv=-mp.log(identity[0,0]/2)/mp.log(4)
print('identity-inferred convolution exponent',mp.nstr(conv,50))
print('identity derivative ratio',mp.nstr(identity[1,0]/identity[0,0],50))
# Snap only after identity determines the primitive decimal; record inference error.
conv_used=mp.mpf('0.5001')
assert abs(conv-conv_used)<mp.mpf('1e-12')
# The file stores 2 partial_z^m partial_zbar^n [v^conv_used G] at z=zbar=1/2.
# Delta=l+1 gives x=Delta-(l+d-2)=0, hence only constant polynomial term.
fa=lambda z,w:2*mp.sqrt(z*w)*((1-z)*(1-w))**conv_used
fb=lambda z,w:2*mp.sqrt(z*w)*((1-z)*(1-w))**(conv_used-mp.mpf('.5'))
rows=[]
for cutoff in [4,12,24,40,52]:
 for m,n in [(0,0),(1,0),(1,1),(2,0),(2,1),(2,2),(3,0),(3,1),(4,0)]:
  for parity in ['all','even','odd']:
   lhs=mp.fsum(a[l]*blocks[l][m,n]*(1 if parity=='all' else 2) for l in range(cutoff+1) if parity=='all' or l%2==(0 if parity=='even' else 1))
   rhs=mp.diff(fa,(mp.mpf('.5'),mp.mpf('.5')),(m,n))
   if parity!='all': rhs+= (1 if parity=='even' else -1)*mp.diff(fb,(mp.mpf('.5'),mp.mpf('.5')),(m,n))
   rows.append(dict(cutoff=cutoff,m=m,n=n,parity=parity,lhs=str(lhs),rhs=str(rhs),error=str(abs(lhs-rhs))))
assert all(v>0 for v in a)
assert all((-1)**l*blocks[l][0,0]>0 for l in range(53))
assert max(mp.mpf(q['error']) for q in rows if q['cutoff']==52)<mp.mpf('3e-15')
report={'effective_even_pole_cutoff':kappa_eff,'primitive_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.glob('*.m'))},'convolution_inferred_from_identity':str(conv),'convolution_used':str(conv_used),'identity_derivative_ratio':str(identity[1,0]/identity[0,0]),'coefficients_first5':[{'spin':l,'collinear_c':str(c[l]),'C1_a':str(a[l]),'stf_kappa':str(mp.factorial(l)/(2**l*mp.rf(mp.mpf('.5'),l))),'C1_convolved_00':str(blocks[l][0,0])} for l in range(5)],'checks':rows}
(out/'free_scalar_checks.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report['coefficients_first5'],indent=2))
for cutoff in [4,12,24,40,52]:
 print('cutoff',cutoff,'max abs error',mp.nstr(max(mp.mpf(q['error']) for q in rows if q['cutoff']==cutoff),12))
for q in rows:
 if q['cutoff']==52: print(q['parity'],q['m'],q['n'],mp.nstr(mp.mpf(q['lhs']),15),mp.nstr(mp.mpf(q['rhs']),15),'err',mp.nstr(mp.mpf(q['error']),6))

