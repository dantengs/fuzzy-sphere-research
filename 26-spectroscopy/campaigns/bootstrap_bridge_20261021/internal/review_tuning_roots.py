"""Read-only scientific/numerical review of saved tuning-root evidence."""
from pathlib import Path
import json,csv,hashlib,math
import numpy as np
P=Path(__file__).resolve().parent
A=json.loads((P/'tuning_raw_energy_audit.json').read_text(encoding='utf-8'))
B=json.loads((P/'tuning_root_scan_evidence.json').read_text(encoding='utf-8'))
verified=[]
for r in A['records']:
    n=r['N']; evidence=next(q for q in B['per_N'] if q['N']==n)
    spec=Path(r['source_files'][1]['path'])
    for src in r['source_files']:assert hashlib.sha256(Path(src['path']).read_bytes()).hexdigest()==src['sha256']
    with spec.open(encoding='utf-8-sig',newline='') as f:raw=list(csv.DictReader(f,delimiter='\t' if spec.suffix=='.tsv' else ','))
    def get(a,b,L,c):
        q=[]
        for x in raw:
            sec=(int(x['sA']),int(x['sB'])) if 'sA' in x else (int(x['block'][1]),int(x['block'][4]))
            if sec!=(a,b) or int(x['L'])!=L or abs(float(x['C2'])-c)>1e-5:continue
            # Match exchange-even anchor when the source records exchange X.
            if a==b and 'X' in x and int(x['X'])!=1:continue
            q.append(float(x['energy']))
        assert q
        return min(q)
    e0=get(0,0,0,0);ej=get(0,1,1,3);et=get(0,0,2,0)
    assert all(abs(x-r[k])<1e-12 for x,k in [(e0,'E0'),(ej,'E_current'),(et,'E_stress')])
    f=2*(et-e0)/(ej-e0)-3
    assert abs(f-r['F'])<1e-12 and abs(f)<=1e-5
    bracket=evidence.get('final_bracket');sf=evidence.get('final_bracket_F')
    if bracket:
        lo,hi=bracket;fl,fh=sf
        assert lo<=r['g']<=hi and fl*fh<0 and hi-lo<=1e-4
        slope=(fh-fl)/(hi-lo)
        assert abs(slope-evidence['final_bracket_secant_slope'])<1e-12
        location=max(abs(r['g']-lo),abs(hi-r['g']))
        bound_scope='distance to at least one root in signed bracket, conditional on continuous F and nonzero current gap'
    else:
        x,y=evidence['points'][-2:];slope=(y['F']-x['F'])/(y['g']-x['g'])
        location=None;bound_scope='no final narrow-bracket location certificate'
    verified.append(dict(N=n,g=r['g'],F=f,current_gap=ej-e0,
        bracket=bracket,root_location_distance_bound=location,root_location_bound_scope=bound_scope,
        secant_slope=slope,linearized_delta_g=-f/slope,
        linearized_tolerance_delta_g_scale=1e-5/abs(slope),
        slope_scope='secant diagnostic only; no derivative lower bound or OPE sensitivity inferred',
        selected_point_next_singlet_spin2_dimension_gap=r['alpha_from_current']*r['next_singlet_L2_gap'],
        sample_count=len(evidence['points']),sampled_interval=[min(x['g'] for x in evidence['points']),max(x['g'] for x in evidence['points'])]))
n11=next(x for x in B['per_N'] if x['N']==11)
pts=[x for x in n11['points'] if x['g']!=n11['g_selected']]
coef=np.polyfit([x['g'] for x in pts],[x['F'] for x in pts],2)
roots=sorted(float(x) for x in np.roots(coef))
assert abs(roots[0]-n11['g_selected'])<1e-12
report=dict(verdict='saved evidence supports finite-N matching root; criticality and global root uniqueness not established',
 operation_scope='read existing saved files only; no eigensolve, retuning, source modification, SSH or cluster submission',
 raw_spectrum_recomputations=8,max_abs_F=max(abs(x['F']) for x in verified),all_within_F_tolerance=True,
 per_N=verified,
 N11_quadratic_interpolation=dict(sampled_points=pts,polynomial_coefficients_descending=coef.tolist(),mathematical_roots=roots,
    selected_root_matches_interpolation=True,second_root_status='unverified polynomial extrapolation root outside g=0.90..0.98; not evidence for a second physical F(g) zero',
    actual_selected_g_replay_F=next(x['F'] for x in verified if x['N']==11),final_narrow_bracket_available=False),
 accepted_conclusions=[
 'All eight stored couplings satisfy the chosen F tolerance when recomputed directly from stored raw energies.',
 'N5--10 and N12 have signed saved brackets of width4.9e-5; selected g is an endpoint, so no half-width error claim.',
 'Nearest-g anchor overlaps support local branch continuity, and the selected lowest singlet spin2 is separated from the next by about0.89--1.02 in current-normalized dimension.',
 'N11 is a quadratic-estimate-plus-replay case, not a final-width-certified bisection case.',
 'N10 locally saved scan contains only two points; no broad search coverage should be attributed to it.'],
 not_established=[
 'Global uniqueness of a physical root, absence of tangential roots or of paired extra crossings between saved samples.',
 'Global absence of branch switching, based only on nearest-g overlaps.',
 'Conserved stress-tensor or current identity from lowest sector energy and imposed dimensions alone; Ward identities, conservation/null relations and generator/multiplet checks remain independent.',
 'A true thermodynamic critical point or removal of every relevant, irrelevant and curvature scaling field.',
 'An OPE error bound from delta-g alone without the observable derivative with respect to g.',
 'Strict integer descendant spacings at finiteN, or an exact CFT algebra inferred from the one tuning condition.'],
 CPT_reason='At first order F is one linear combination sum_a u_a*(delta_tau,a -3*delta_J,a/2) in a common energy unit. Setting it to zero need not set each u_a to zero; it may cancel terms or be insensitive to a direction.',
 spectrum_definition_review='Delta_J=2 fixes the energy unit; F=0 fixes the selected stress candidate at Delta=3. Other dimensions and descendant energy differences are not thereby constrained. Energy-masked raising operators select positive gaps, not gaps equal to1.',
 primary_sources=[
 dict(url='https://arxiv.org/html/2602.04958v1',sections='2.1 equations2.5--2.8; section4 overlap assumptions'),
 dict(url='https://arxiv.org/html/2504.00842v2',sections='5.5.1 independent CPT couplings and curvature terms;6--7 OPE and mixing'),
 dict(url='https://arxiv.org/html/2306.16435',sections='II.3 andIII.5 fixed-bare-coupling versus tuning-path and walking-region interpretation')])
(P/'tuning_root_scientific_review.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(verdict=report['verdict'],max_abs_F=report['max_abs_F'],N11_roots=roots,records=verified),ensure_ascii=False,indent=2))
