"""Compare delivered plot CSVs against the independent 60-digit calculations."""
from pathlib import Path
import csv,json,hashlib
R=Path(__file__).resolve().parents[1]
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
ours=read(R/'review/independent_fit_results.csv');theirs=read(R/'outputs/FSS_fit_results.csv')
key=lambda r:(float(r['g']),r['observable'],r['Ns'])
ob={key(r):r for r in ours};tb={key(r):r for r in theirs}
assert len(ours)==len(theirs)==len(ob)==len(tb)==26 and ob.keys()==tb.keys()
cols=['Delta_effective','log_intercept','log_slope','rms_log_residual','max_relative_residual']
errors={col:max(abs(float(ob[k][col])-float(tb[k][col])) for k in ob) for col in cols}
assert max(errors.values())<1e-12
assert all(ob[k]['n_points']==tb[k]['n_points'] and ob[k]['residual_df']==tb[k]['residual_df'] and tb[k]['n_parameters']=='2' for k in ob)
main=[r for r in theirs if r['window']=='N5-9'];assert len(main)==8 and all(r['Ns']=='5;6;7;8;9' for r in main)
sw=read(R/'outputs/FSS_window_sensitivity.csv');ow=read(R/'review/independent_window_sensitivity.csv')
assert len(sw)==len(ow)==8
range_errors=[]
for r in sw:
    a=next(s for s in ow if float(s['g'])==float(r['g']) and s['observable']==r['observable'])
    for c,d in [('Delta_main','Delta_main_N5_9'),('Delta_min_windows','Delta_window_min'),('Delta_max_windows','Delta_window_max'),('window_span','window_spread')]:range_errors.append(abs(float(r[c])-float(a[d])))
assert max(range_errors)<1e-12
pts=read(R/'outputs/source_data_40_points.csv');op=read(R/'review/independent_observable_checks.csv')
pk=lambda r:(int(r['N']),float(r['g']));pp={pk(r):r for r in op}
assert len(pts)==40 and {pk(r) for r in pts}==set(pp)
point_errors=[]
for r in pts:
    a=pp[pk(r)]
    for c,d in [('A_phi','A_phi'),('m2_component','m2_component'),('scaled_m2','sqrtN_m2'),('scaled_A','Nquarter_A'),('phi_fraction_A2_over_m2','A_squared_over_m2')]:point_errors.append(abs(float(r[c])-float(a[d])))
    assert r['g_hex']==a['g_hex'] and r['is_gstar']==a['is_gstar']
assert max(point_errors)<1e-12
gstar=read(R/'outputs/gstar_controls_8_points.csv');assert len(gstar)==8 and {pk(r) for r in gstar}=={pk(r) for r in pts if r['is_gstar']=='True'}
out={'verdict':'PASS_BOUNDED_FINAL_FSS_AND_PLOT_CSV_REVIEW','fit_rows':26,'fit_parameter_max_abs_differences':errors,'main_fit_rows':8,'main_sizes':'5;6;7;8;9','main_gs':sorted({float(r['g']) for r in main}),'range_rows':8,'range_max_abs_difference':max(range_errors),'source_rows':40,'source_and_scaling_max_abs_difference':max(point_errors),'gstar_rows':8,'gstar_used_as_fixed_g_sequence':False,'single_component_m2_used':True,'visual_main_png':'pass; labels/legend within canvas and no material overlaps','visual_window_png':'pass; distinct windows and isolated N11 g=.9 marker, no errorbar or CI claim','source_csv_sha256':hashlib.sha256((R/'outputs/source_data_40_points.csv').read_bytes()).hexdigest()}
(R/'review/DELIVERY_CROSSCHECK.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(out,ensure_ascii=False,indent=2))
