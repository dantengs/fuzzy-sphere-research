"""Strict comparison of complete, equal-window outputs. No minimum-row matching."""
import csv, json, pathlib, sys, collections, tomllib, math, subprocess, hashlib
root=pathlib.Path(sys.argv[1]); base=pathlib.Path(sys.argv[2])
fixture_only=len(sys.argv)>3 and sys.argv[3]=='--fixture'
# Production also compares covariant full K2/projectors/H mixing and signed Gamma matrices.
if not fixture_only:
    if not (base/"gauge").is_dir(): raise ValueError('missing mandatory gauge reference')
    rm=json.loads((base/'reference_manifest.json').read_text())
    if len(rm['matrix_output_sha256'])!=110:raise ValueError('incomplete matrix reference')
    for name,sha in rm['matrix_output_sha256'].items():
        if hashlib.sha256((base/'gauge'/name).read_bytes()).hexdigest()!=sha:raise ValueError('reference SHA mismatch '+name)
    sg0=tomllib.loads((root/'source_gate.toml').read_text())
    for key,rec in sg0['blocks'].items():
        if hashlib.sha256((root/'gauge_maps'/(key+'.csv')).read_bytes()).hexdigest()!=rec['gauge_map_sha']:raise ValueError('gauge map SHA mismatch '+key)
    c='/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v0115/v0115/Tcc_v0.0.1'
    subprocess.run(['/cluster/releases/current/software/julia/1.11.7/bin/julia','--startup-file=no',
        '--project=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/env','--threads=64',
        str(pathlib.Path(__file__).with_name('gauge_gate.jl')),c,str(root),str(base/'gauge')],check=True)
def rows(p):
    with open(p,encoding="utf-8",newline="") as f: return list(csv.DictReader(f))
def group(rs, key):
    d=collections.defaultdict(list)
    for r in rs: d[key(r)].append(r)
    return {k:sorted(v,key=lambda r:float(r["energy"])) for k,v in d.items()}
key=lambda r:(r["pair"],int(r["L"]),int(r["C2"]),float(r["threshold"]))
a=group(rows(root/"kk/projected_states.csv"),key); b=group(rows(base/"projected_states.csv"),key)
issues=[]; maxe=maxd=maxk=0.; compared=0
def number(row,field):
    x=float(row[field])
    if not math.isfinite(x): raise ValueError(f"nonfinite {field}: {row}")
    return x
for k in sorted(a.keys()|b.keys()):
    aa=a.get(k,[]);bb=b.get(k,[])
    if len(aa)!=len(bb): issues.append({"key":k,"tcc_count":len(aa),"reference_count":len(bb)});continue
    for x,y in zip(aa,bb):
        maxe=max(maxe,abs(number(x,"energy")-number(y,"energy")))
        maxd=max(maxd,abs(number(x,"delta")-number(y,"delta")))
        maxk=max(maxk,abs(number(x,"K2")-number(y,"K2_expectation")));compared+=1
if maxe>1e-6 or maxd>1e-6 or maxk>1e-5: issues.append({"KK_numeric_difference_exceeds_gate":True})
ta=rows(root/"ope/phi_phi_towers.csv");tb=[r for r in rows(base/"projected_towers.csv") if int(r["L"])==0]
ta=[dict(x, L="0",pair="s0_s0",threshold=x["basis"].split("_t")[-1]) for x in ta if x["basis"].startswith("projected_t")]
oa=group(ta,key); ob=group(tb,key); od=of=0.;on=0
for k in sorted(oa.keys()|ob.keys()):
    aa=oa.get(k,[]);bb=ob.get(k,[])
    if len(aa)!=len(bb): issues.append({"OPE_key":k,"tcc_count":len(aa),"reference_count":len(bb)});continue
    for x,y in zip(aa,bb):
        od=max(od,abs(number(x,"delta_current_scaled")-number(y,"delta")))
        of=max(of,abs(number(x,"finite_N_magnitude")-number(y,"finite_N_magnitude")));on+=1
if od>1e-6 or of>1e-6: issues.append({"OPE_numeric_difference_exceeds_gate":True})
sg=tomllib.loads((root/"source_gate.toml").read_text())
tg=tomllib.loads((root/"target_gate.toml").read_text())
gauge=tomllib.loads((root/"gauge_comparison_3270.toml").read_text()) if not fixture_only else {"status":"not_run_fixture"}
if not fixture_only and gauge["status"]!='PASS':issues.append({"gauge_gate_failed":True})
if compared != 812 or on != len(tb) or not on: issues.append({"missing_expected_coverage":True,"KK_expected":812,"OPE_expected":len(tb)})
expected=json.loads((base/"anchors.json").read_text())
ope=tomllib.loads((root/"ope/ope.toml").read_text())
anchor_differences={}
for field,value in expected.items():
    diff=abs(number(ope,field)-float(value));anchor_differences[field]=diff
    if diff>1e-7: issues.append({"OPE_anchor":field,"difference":diff})
report={"status":"PASS" if not issues and sg["status"]==tg["status"]=="PASS" else "FAIL", "reference":"Job3270",
    "KK_rows_compared":compared,"KK_groups":len(a.keys()|b.keys()),"max_KK_energy_difference":maxe,
    "max_KK_delta_difference":maxd,"max_K2_expectation_difference":maxk,"OPE_rows_compared":on,
    "max_OPE_delta_difference":od,"max_OPE_magnitude_difference":of,"OPE_thresholds":[0.05,0.1,0.25,0.5],"issues":issues,
    "OPE_scope":"L0 singlet/tensor towers at all four KK thresholds, anchors, signed rank0/rank2 matrices; higher-spin towers beyond these not compared",
    "gauge_comparison":gauge,
    "OPE_anchor_differences":anchor_differences,
    "boundary":"finite N, fixed saved window; this does not certify primary identities"}
(root/"comparison_3270.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
print(json.dumps(report)); sys.exit(0 if report["status"]=="PASS" else 2)
