"""Bounded final-table check against independently constructed grid sets."""
from pathlib import Path
from decimal import Decimal
from collections import Counter
import csv,json,struct,hashlib
R=Path(__file__).resolve().parents[1]
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
raw=read(R.parent/'fig3_m2_submit_20261023/results_N5_12_all.csv')
key=lambda r:(int(r['N']),float(r['g']))
done={key(r) for r in raw}
local={(n,g) for n in range(5,13) for g in [.885,.895,.9,.905]}
wide={(n,float(Decimal(i)/10)) for n in range(5,13) for i in range(21)}
p1=local-done;p2={x for x in wide-done-p1 if x[1]>0};p3={x for x in wide-done if x[1]==0}
expected={'P1_COMMON_GRID_ALL_32.csv':local,'P1_MISSING_11.csv':p1,'WIDE_GRID_ALL_168.csv':wide,'P2_MISSING_POSITIVE_152.csv':p2,'P3_G_ZERO_SPECIAL_8.csv':p3,'ALL_TARGETS_UNION_192.csv':local|wide}
checks={}
for fn,points in expected.items():
    rows=read(R/fn);assert len(rows)==len(points)==len({key(r) for r in rows}) and {key(r) for r in rows}==points
    for r in rows:
        n,g=key(r)
        assert float(r['g_decimal'])==g and r['g_hex']==g.hex()
        assert r['g_bits']==bin(int.from_bytes(struct.pack('>d',g),'big'))[2:].zfill(64)
        assert (r['already_measured']=='True')==((n,g) in done)
        assert r['submitted']=='False' and r['new_current_or_stress_required']=='False'
        if g==0:assert 'degeneracy' in r['required_action']
    checks[fn]={'rows':len(rows),'reused':sum(key(r) in done for r in rows),'all_exact_float_fields_agree':True}
assert not(p1&p2 or p1&p3 or p2&p3)
assert p1|p2|p3==(local|wide)-done and len(p1|p2|p3)==171
fits=read(R/'LARGE_N_FSS_COMPARISON.csv');ours=read(R/'review/independent_N11_window_comparison.csv')
fk=lambda r:(float(r['g']),r['observable'],r['Ns'])
ob={fk(r):r for r in ours};fiterr=max(abs(float(r['Delta_effective'])-float(ob[fk(r)]['Delta_effective'])) for r in fits)
assert len(fits)==14 and fiterr<1e-12
assert all(int(r['residual_df'])==int(ob[fk(r)]['df']) for r in fits)
summary=read(R/'WINDOW_STABILITY_SUMMARY.csv');review=json.loads((R/'review/EXTENSION_REVIEW_CHECKS.json').read_text(encoding='utf8'))
for s in summary:
    a=next(r for r in review['sensitivity'] if r['observable']==s['observable'])
    assert abs(float(s['window_span_without_N11'])-a['range_before'])<1e-12
    assert abs(float(s['window_span_with_N11'])-a['range_after'])<1e-12
    assert s['improved_by_this_spread_metric']=='False'
res=read(R/'RESOURCE_PLAN.csv')
assert sum(int(r['new_unique_points']) for r in res if r['phase']=='P1')==11
assert sum(int(r['new_unique_points']) for r in res if r['phase']=='P2')==152
plan=json.loads((R/'EXPANSION_PLAN.json').read_text(encoding='utf8'))
assert plan['submitted'] is False
vp=R.parent/'fig3_redraw_20261024/validation/validated_points.csv'
assert hashlib.sha256(vp.read_bytes()).hexdigest()==plan['source_sha256']
validated=read(vp);assert {key(r) for r in validated}==done
rb={key(r):r for r in raw}
assert all(float(r[c])==float(rb[key(r)][c]) for r in validated for c in ['m2_component','A_phi'])
result={'verdict':'PASS_FINAL_EXTENSION_PLAN_METADATA_REVIEW','tables':checks,'phases_pairwise_disjoint':True,'new_union_points':171,'positive_new':163,'zero_special':8,'delivered_fit_rows':14,'max_Delta_difference_from_independent60digit':fiterr,'matched_window_stability_summary_pass':True,'resource_point_totals_match':True,'validated_source_hash_matches':True,'validated_numeric_values_equal_original40points':True,'source_hash_note':'Plan hash identifies validation/validated_points.csv; independent audit hash identifies original results_N5_12_all.csv. Numerical values agree.','README_review':'narrow prior scope acknowledged; no broad-g timing guarantee; g0 blocked pending degeneracy resolution; no actual submission; independent output root/atomic merging specified','no_remaining_blocking_findings':True}
(R/'review/FINAL_PLAN_REVIEW.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(result,ensure_ascii=False,indent=2))
