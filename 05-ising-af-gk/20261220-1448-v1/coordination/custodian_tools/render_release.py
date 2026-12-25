from pathlib import Path
import csv,json,hashlib,datetime
P=Path('released')
R=P/'reconciliation'
def read(p): return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
d=read(P/'audit.json')
assert sha(P/'audit.json')==read(P/'export.json')['sha256']
for f,k in [('terminal.txt','terminal'),('termination.json','termination'),('invocation.json','invocation'),('authorization.json','authorization')]:
 assert sha(R/f)==read(R/'release.json')[k+'_sha256']
assert read(R/'invocation.json')['attestation']==d['attestation']
assert d['status']=='inconclusive' and not d['missing_or_ambiguous_beta'] and not d['partial_sections']
def table(name,rows):
 with (P/name).open('x',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys())
  w.writeheader()
  w.writerows(rows)
def dump(name,x): (P/name).write_text(json.dumps(x,indent=2),encoding='utf8')
levels=[]
states=[]
changes=[]
mat=[]
diag=[]
brief=[]
mx=[]
for row in d['rows']:
 l,j=row['label'],row['index']
 for c in row['changes']:
  changes.append(dict(sector=l,ordinal=j,grid_a=c['pair'][0],grid_b=c['pair'][1],a_minus_b=c['delta'],passed=c['passed']))
 for g in row['grids']:
  i=g['grid']
  p=d['predictions'][i]
  t=p['identity']
  s=p['sectors'][l]
  n=g['finite_index']
  key=f'finite-{n}'
  assert not s['missing'] and not s['unstable'] and not any(s['unresolved'])
  assert not g['reason'] and not any(g['target_reasons'].values())
  assert g['passed'] and g['precision']
  assert all('error' not in z and z['missing']==0 for z in s['replicates'].values())
  a=dict(grid=i,beta=t['beta'],dt=t['dt'],sector=l,ordinal=j,M=0,MC=g['value'],SE=g['se'],bias=g['bias'],stream_SE=g['stream'],ED=d['spectra'][l][j],projected=d['matrices']['projected'][l][j],finite=d['matrices']['finite'][n]['roots'][l][j],delta_ED=g['deltas']['full'],delta_projected=g['deltas']['projected'],delta_finite=g['deltas'][key],metric_min=s['metric'][0],condition=s['condition'],residual=s['residual'],missing=s['missing'],unstable=s['unstable'],precision=g['precision'],local_pass=g['passed'],source=g['source'])
  levels.append(a)
  for m in ([0,-1,1] if l=='L1-' else [0]):
   states.append(dict(grid=i,sector=l,ordinal=j,M=m,representative_energy=a['MC'],representative_SE=a['SE'],ED_representative=a['ED'],method='symmetry inferred from M=0, shared estimate' if m else 'direct M=0'))
for i,p in enumerate(d['predictions']):
 t=p['identity']
 diag.append({k:v for k,v in p.items() if k!='sectors'}|{'sectors':{k:{x:y for x,y in v.items() if x!='replicates'} for k,v in p['sectors'].items()}})
 for a in levels:
  if a['grid']==i:
   brief.append('| {grid} | {beta} | {dt} | {sector} | {ordinal} | {MC:.9f} | {SE:.9f} | {ED:.9f} | {delta_ED:+.9f} | {bias:+.3e} | {stream_SE:.6g} |'.format(**a))
for c in d['matrix_checks']:
 i=c['grid']
 name=c['matrix']
 p=d['predictions'][i]
 n=d['rows'][0]['grids'][i]['finite_index']
 for a in range(4):
  for b in range(4):
   mat.append(dict(grid=i,matrix=name,row=a,column=b,MC=p['mean'][int(name=='K')][a][b],continuous_ED=d['matrices']['finite'][n][name][a][b],delta=c['delta'][a][b],SE=c['se'][a][b],matrix_pass=c['passed']))
 v=[x for x in mat if x['grid']==i and x['matrix']==name]
 mx.append('| %d | %s | %.8g | %.8g | %.8g | %.8g |'%(i,name,max(abs(x['delta']) for x in v),max(x['SE'] for x in v),p['anti'][int(name=='K')],p['imaginary'][int(name=='K')]))
assert (len(levels),len(states),len(mat),len(changes))==(16,24,128,12)
assert all(c['passed'] for c in changes+d['matrix_checks'])
for name,rows in [('levels.csv',levels),('states.csv',states),('changes.csv',changes),('matrix-errors.csv',mat)]:table(name,rows)
dump('diagnostics.json',dict(grids=diag,reference=d['matrices'],spectra=d['spectra'],ED_checks=d['diagnostics'],coverage=d['coverage']))
summary="""# Ising finite-time G/K benchmark · post-lock release

**Frozen decision — INCONCLUSIVE. No enlargement.** The jobs and one audit invocation completed successfully. The audit saved all descriptive comparisons before its certification step rejected the multiplicity schema. No scientific rerun, second audit, patched verdict or threshold adjustment occurred.

## Why the decision stopped

ED reference.py 153–167 initializes multiplicities for every angular momentum and parity, including the empty L1+ sector. ED returned L0+ = 2, L0− = 1, L1+ = 0, L1− = 3. These account for the declared six states. The frozen audit's evidence.py 159 demands exact serialized equality to a mapping with only the three nonempty labels. It raised ValueError in check_ed. The ED worker reported no internal failures. This is a producer/validator mismatch missed in independent review. The complete exception is in audit.json under error. Empty L1+ contributes no additional root.

The residual-name, nonnegativity, tolerance and empty failure-list checks preceded the exception. Subsequent dimension, H0, matrix-exponential and sector rechecks in evidence.py 160–180 and final aggregate gates in audit.py 179–188 were not completed. No substitute acceptance is assigned. The engineering criterion for expansion remains unmet.

## All measured roots

Absolute Hamiltonian units. Ordinals and grid indices are zero-based within the frozen order. Delta is MC minus full ED. MC is uncorrected. SE is the joint block jackknife marginal standard error. Bias is the jackknife estimate, and stream SE is the spread of independent stream estimates divided by the square root of stream count. Neither is an extra additive error. The primary grid is 3.

| Grid | β | Δτ | Sector | Ord. | MC | SE | Full ED | Delta | Bias | Stream SE |
|---:|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|
""" + '\n'.join(brief)+"""

Each grid has four direct M=0 roots. In each grid the L1− M=0 estimate also supplies the M=−1 and M=+1 energies by rotational symmetry. They share that estimate and its uncertainty exactly. They were never sampled separately. The remaining three states have L=0. No missing, extra, reduced, unstable or unresolved direct root was recorded. ED checked magnetic partners internally and exported one energy representative per multiplet.

All 16 local root records have precision and passed set true. All 12 prescribed differences passed, including both step halvings and the fine-step beta change. The largest absolute full-ED deviation is 0.00185110114 on grid 1, L0+ ordinal 0. The primary maximum is 0.00180037326 on L0+ ordinal 1. These are descriptive comparisons. The reported errors are statistical, without a simultaneous coverage guarantee. The fixed absolute discrepancy allowance is not a bound on step bias.

## Propagation and phase

| Grid | Matrix | Max absolute delta | Max SE | Anti-Hermitian difference norm | Imaginary norm |
|---:|:---|---:|---:|---:|---:|
""" + '\n'.join(mx)+"""

All eight recorded matrix checks passed across 128 entries, including cross-sector entries. Each compares real symmetrized MC means to absolutely normalized continuous ED boundary matrices. Ordered columns are the two equal X-spinor determinants followed by the normalized mixed sum and difference. Anti-Hermitian difference means the Frobenius norm of the raw mean minus its adjoint, before symmetrization.

The four diagonal phase ratios by grid and boundary are

""" + '\n'.join('- Grid %d — '%i+', '.join('%.8f'%y for y in p['phase']) for i,p in enumerate(d['predictions']))+"""

All reported denominators are positive and ratios exceed the planned floor. These ratios diagnose phase cancellation and do not prove configuration positivity. The largest central MC pencil residual is about 3.21e−15. ED's largest recorded residual is the exponential check, about 8.89e−15. The generalized eigenvalues in complete invariant sectors can be unchanged under an invertible change of propagated columns. Matrix agreement tests the finite-time amplitudes more directly, within the frozen tolerances. Neither this check nor the level differences establish the convergence order or control a larger truncated subspace. These absolute finite-system energies do not establish criticality, a CFT spectrum or scaling dimensions.

## Attempts, resources and custody

- Preflight 32016 completed. ED 32017 ran for 1 s and MC 32018 for 16 min 7 s. Audit 32025 ran for 5 s. All three production/analysis jobs completed with exit 0:0, no requeue or restart, on epyc7j13-256-0. Each requested one CPU per task. Slurm allocated two CPU units per node. Memory requests were 2 GiB ED, 4 GiB MC and 2 GiB audit. Limits were 1 h, 12 h and 1 h respectively. Audit process wall time was 4.515 s, CPU 2.329 s and peak RSS 95,880 KiB. The accounting query returned no rows. Worker CPU and RSS are not exposed in the reviewed key-free validation summaries. No estimate replaces them.
- Each grid used eight streams of 64 blocks with 512 independent half-pairs per block. Every grid replayed identically against its locked prediction with 512 verified blocks. No absent, invalid, quarantined, unexpected, receipt-only or failed items appeared in either role inventory. Each role had three receipt events with no validation issues. All central and replicate spectra remain in audit.json.
- ED live capture failed after Slurm purged the record. The separately registered archived scheduler observation was used by capture v2. Its two copies are the same observation. MC used live capture v1. The failed capture is retained and did not rerun ED. Both role archives and the encrypted audit remain in protected custody. The release includes the original lossless plaintext audit and registration evidence, without keys.
- CUSTODY_SCOPE.md governs the shared researcher account. Clean authors, distinct role snapshots, paths and keys, and no cross-reading provide procedural blinding only. The coordinator supplied that infrastructure clarification. No same-UID owner protection is claimed. Both locks and an independent audit preceded unblinding. Release is restricted to the requesting user and workspace.

## Evidence index

- [Original audit](audit.json) retains the full attestation, diagnostics, failures, coverage, locked and replayed predictions, every deletion and stream result and all comparisons. [Export receipt](export.json) binds its digest to the encrypted audit and release record.
- [Levels](levels.csv) gives every direct root with all three references and signed differences. [States](states.csv) expands the magnetic multiplicity with explicit provenance. [Changes](changes.csv) reports the first grid minus the second.
- [Matrix errors](matrix-errors.csv) gives every entry and SE. [Diagnostics](diagnostics.json) includes the full deterministic H0, projected and finite targets, ED residuals, metric spectra, condition numbers, phase denominators and joint covariances. Root covariance uses the supplied axes. Matrix covariance uses G then K in row-major order. Raw complex blocks remain sealed in the archived inputs and are not in the exported audit.
- [Custody records](reconciliation/) include the frozen plan, contract, pins, scheduler records, review basis, validation outcomes and failed capture record. [SHA256SUMS](SHA256SUMS) covers every other release file.
"""
(P/'RESULTS.md').write_text(summary,encoding='utf8')
(P/'SHA256SUMS').write_text(''.join(sha(f)+'  '+f.relative_to(P).as_posix()+'\n' for f in sorted(P.rglob('*')) if f.is_file() and f.name!='SHA256SUMS'),encoding='utf8')
print('verified release tables and bindings')

