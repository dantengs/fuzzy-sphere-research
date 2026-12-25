"""Unambiguous primitive-key/row-ID join to the historical 620-row final table."""
import collections
import csv
import json
from oracle import HERE, close, fixture_suite
OLD=HERE.parents[1]/'xy_ope_final_20261017/tables'

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def key(r):return (int(r['N']),r['sector'],r['insertion'],int(r['rank']),r['X_label'],r['Z_label'])

def main():
    fixture_suite()
    changed={key(r):r for r in read(HERE/'legacy_source_comparison.csv') if r['parts_changed_at_audit_tolerance']=='True'}
    selected=read(OLD/'per_N_selected.csv');final=read(OLD.parent/'combined_tables/final.csv');allrows=read(OLD/'per_N_rows.csv')
    matched=collections.defaultdict(list)
    for r in allrows:
        k=key(r)
        if k in changed:
            old=changed[k]
            if close(float(r['me_1']),float(old['old_me1'])) and close(float(r['me_2']),float(old['old_me2'])):matched[k].append(r)
    selected_ids={r['raw_row_id'] for r in selected}
    mapped=[];affected_ids=set();affected_channels=set()
    for k,rs in matched.items():
        for r in rs:
            selected_flag=r['raw_row_id'] in selected_ids
            if selected_flag:affected_ids.add(r['raw_row_id']);affected_channels.add(r['channel_key'])
            mapped.append({'N':k[0],'sector':k[1],'insertion':k[2],'rank':k[3],'X_label':k[4],'Z_label':k[5],
              'old_raw_row_id':r['raw_row_id'],'channel_key':r['channel_key'],'channel':r['channel'],
              'old_row_status':r['status'],'old_selected':selected_flag,'old_key_matches':len(rs),
              'delta_me1':changed[k]['delta_me1'],'delta_me2':changed[k]['delta_me2']})
    out=[]
    for r in final:
        ids=set(r['raw_rows'].split(';'));affected=ids&affected_ids
        if affected or r['channel_key'] in affected_channels:
            out.append({'channel_key':r['channel_key'],'channel':r['channel'],'preferred_route':r['route'],
              'direct_preferred_curve_affected':bool(affected),'affected_preferred_raw_row_ids':';'.join(sorted(affected)),
              'some_selected_route_affected':r['channel_key'] in affected_channels,
              'historical_verdict':'需限定','action':'recompute from fullQ; this does not assert all historical coefficients are wrong'})
    for name,rows in [('legacy_changed_rows_old_mapping.csv',mapped),('legacy_620_affected_channels.csv',out)]:
        with (HERE/name).open('w',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    summary={'historical_final_file':str(OLD.parent/'combined_tables/final.csv'),
      'historical_final_rows':len(final),'changed_primitive_keys':len(changed),'keys_matched_old_analysis':len(matched),
      'keys_unmatched':len(set(changed)-set(matched)),
      'keys_multiple_old_rows':sum(len(v)>1 for v in matched.values()),
      'changed_old_analysis_rows':len(mapped),'changed_old_selected_rows':len(affected_ids),
      'final_channels_some_selected_route_affected':len(out),
      'final_channels_preferred_raw_curve_affected':sum(r['direct_preferred_curve_affected'] for r in out)}
    (HERE/'legacy_620_join_summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary))
if __name__=='__main__':main()
