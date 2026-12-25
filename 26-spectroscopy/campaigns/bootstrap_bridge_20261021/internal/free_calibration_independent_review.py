"""Independent exact Wick-normalization review of the proposed free calibration."""
from pathlib import Path
import json, re, csv, math
import sympy as s
ROOT=Path(__file__).resolve().parent
RUN=Path('D:/WorkSpace/mathematica/cftboot_cluster/SO5_DQCP/vst_mixing/Proj_SO5_3d_L13_Evst_free_fixDv0.5001Dt1.0002_maxS_nvg')
# Explicit orthonormal basis of real symmetric traceless 5x5 matrices.
E=[]
for i in range(5):
    for j in range(i):
        m=s.zeros(5);m[i,j]=m[j,i]=1/s.sqrt(2);E.append(m)
for k in range(1,5):
    m=s.zeros(5)
    for i in range(k):m[i,i]=1/s.sqrt(k*(k+1))
    m[k,k]=-k/s.sqrt(k*(k+1));E.append(m)
assert len(E)==14
assert all(s.simplify(s.trace(x*y))==int(i==j) for i,x in enumerate(E) for j,y in enumerate(E))
# For each fixed output tensor C, squared norm of Tr(E_A E_B E_C) is27/20.
trace_norms=[s.simplify(sum(s.trace(a*b*c)**2 for a in E for b in E)) for c in E]
assert trace_norms==[s.Rational(27,20)]*14
# Wick: <phi_i phi_j S>=sqrt(2/5)delta_ij;
# <phi_i phi_j T_A>=sqrt(2)E_Aij;
# <SSS>=<S T_A T_B>/delta_AB=2sqrt(2/5);
# <T_A T_B T_C>=2sqrt(2)Tr(E_A E_B E_C).
iso=[s.sqrt(s.Rational(2,5)),s.sqrt(s.Rational(28,5)),2*s.sqrt(s.Rational(2,5)),2*s.sqrt(s.Rational(2,5)),s.sqrt(s.Rational(54,5))]
group=[s.Integer(1),14**(-s.Rational(1,4)),s.Integer(1),s.Integer(1),14**(-s.Rational(1,4))]
names=['svv','vvt','sss','stt','ttt']
raw=(RUN/'EFM/Spectrum_1.00179263384.m').read_text(encoding='utf-8-sig').replace('\\\n','').replace('\\\r\n','')
segment=raw.split('Channel["V$theta", 0] -> {{0., {',1)[1].split('}}}',1)[0]
numeric=[float(v) for v in re.findall(r'([0-9]+\.[0-9]+)`200\.',segment)]
assert len(numeric)==5
table=[]
for name,li,gg,num in zip(names,iso,group,numeric):
    beta=s.simplify(li*gg)
    table.append(dict(channel=name,free_iso_diagonal_exact=str(li),free_iso_diagonal=float(li),free_beta_exact=str(beta),free_beta=float(beta),numeric_free_beta=num,numeric_over_analytic=num/float(beta),numeric_relative_error_percent=100*(num/float(beta)-1)))
log=(RUN/'EFM/EFM_SE_1.00179263384_spectrum.log').read_text()
assert 'indices = [1, 3, 4]' in log and 'indices = [2, 5]' in log and 'initializer only' in log
diag=(RUN/'EFM/EFM_SE_1.00179263384_diagnostics.m').read_text().splitlines()[1]
diagnostics={k:float(re.search('"'+k+'" -> ([0-9.]+)',diag).group(1)) for k in ['globalResidual','selectedResidual']}
diagnostics['rankRatios']=[float(x) for x in re.findall('"rankRatio" -> ([0-9.]+)',diag)]
report=dict(verdict='accept_analytic_reference_ratios; numeric_free_denominator_diagnostic_only',
 definitions={'phi':'<phi_i phi_j>=delta_ij','S':':phi_i phi_i:/sqrt(10)','T_A':':phi_i E_Aij phi_j:/sqrt(2)','E_A':'real symmetric traceless, Tr(E_A E_B)=delta_AB'},
 trace_CG_norm_squared_exact='27/20',explicit_tensor_basis_checks=14,table=table,
 diagnostics=diagnostics,
 accepted_identity='lambda_FS_iso/lambda_free_iso = beta_FS/beta_free_analytic, for matching route, representations, spin and field phases',
 coordinate_caveat='When using beta_i/beta_vvt scan coordinates, normalize the free reference by its beta_vvt too; the result is R_i/R_vvt, not R_i.',
 limitations=['No hypothesis FS equals free is needed or allowed to determine conversion constants.',
 'The numerical free run optimizes Delta_s at fixed Delta_v=0.5001, Delta_t=1.0002, Lambda13; exact Gaussian OPEs are not imposed.',
 'Two Vtheta blocks have non-negligible rank-one approximation errors and initializer-only warnings.',
 'globalResidual and selectedResidual refer to stored spectrum-factorization diagnostics; not established as full crossing residuals.',
 'Positive free denominators cannot cure SSS finite-size sign change or unstable extrapolation.',
 'Preserve a single common S field phase, not pointwise absolute values.',
 'Normalization cancellation does not remove finite-N local-insertion contamination or model-dependent extrapolation uncertainty.'])
export=ROOT.parent/'output/FS_bootstrap_free_calibrated_comparison_20261022.csv'
if export.exists():
    with export.open(encoding='utf-8-sig',newline='') as f:exported=list(csv.DictReader(f))
    reference=json.loads((ROOT/'conversion_analysis.json').read_text(encoding='utf-8'))
    boot=json.loads((ROOT/'bootstrap_source_extract.json').read_text(encoding='utf-8'))
    assert len(exported)==5
    def eq(a,b):assert math.isclose(float(a),float(b),abs_tol=1e-13,rel_tol=1e-13),(a,b)
    ref=exported[1]
    for r,ours in zip(exported,table):
        name=r['channel'];assert name==ours['channel']
        eq(r['free_FS_iso_diagonal'],ours['free_iso_diagonal']);eq(r['free_bootstrap_beta_analytic'],ours['free_beta'])
        eq(r['free_bootstrap_beta_numerical'],ours['numeric_free_beta'])
        eq(r['free_numerical_relative_bias'],ours['numeric_over_analytic']-1)
        leaf=reference['leading'][name]
        phase=-1 if name in ('svv','sss','stt') else 1
        fs10=phase*leaf['source']['lambda_iso_N10'];fsinf=phase*leaf['source']['iso_intercept']
        eq(r['FS_iso_N10_phase_aligned'],fs10)
        eq(r['FS_over_analytic_free_N10'],fs10/ours['free_iso_diagonal'])
        eq(r['FS_over_analytic_free_infinity_linear'],fsinf/ours['free_iso_diagonal'])
        eq(r['FS_over_analytic_free_infinity_sensitivity'],leaf['source']['iso_err_with_model']/ours['free_iso_diagonal'])
        beta=float(boot['leading_absolute_beta_from_Vtheta_factor'][name])
        eq(r['bootstrap_beta_interacting_EFM'],beta)
        eq(r['bootstrap_over_analytic_free_EFM'],beta/ours['free_beta'])
        eq(r['bootstrap_over_numerical_free_EFM_diagnostic'],beta/ours['numeric_free_beta'])
        eq(r['FS_double_ratio_N10'],float(r['FS_over_analytic_free_N10'])/float(ref['FS_over_analytic_free_N10']))
        eq(r['FS_double_ratio_infinity_linear'],float(r['FS_over_analytic_free_infinity_linear'])/float(ref['FS_over_analytic_free_infinity_linear']))
        eq(r['bootstrap_double_ratio_analytic_free'],float(r['bootstrap_over_analytic_free_EFM'])/float(ref['bootstrap_over_analytic_free_EFM']))
        eq(r['bootstrap_double_ratio_numerical_free_diagnostic'],float(r['bootstrap_over_numerical_free_EFM_diagnostic'])/float(ref['bootstrap_over_numerical_free_EFM_diagnostic']))
        if name=='vvt':
            eq(r['FS_double_ratio_infinity_lower_sensitivity'],1);eq(r['FS_double_ratio_infinity_upper_sensitivity'],1)
        else:
            ni=float(r['FS_over_analytic_free_infinity_linear']);ne=float(r['FS_over_analytic_free_infinity_sensitivity'])
            di=float(ref['FS_over_analytic_free_infinity_linear']);de=float(ref['FS_over_analytic_free_infinity_sensitivity'])
            assert di>de
            corners=[(ni+aa*ne)/(di+bb*de) for aa in (-1,1) for bb in (-1,1)]
            eq(r['FS_double_ratio_infinity_lower_sensitivity'],min(corners));eq(r['FS_double_ratio_infinity_upper_sensitivity'],max(corners))
        assert 'initializer_only' in r['free_EFM_calibration_status']
        if name=='sss':assert 'unconverged' in r['FS_infinity_status']
    report['exported_csv_rows_independently_checked']=5
    report['exported_csv_absolute_and_double_ratios_pass']=True
(ROOT/'free_calibration_review.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
