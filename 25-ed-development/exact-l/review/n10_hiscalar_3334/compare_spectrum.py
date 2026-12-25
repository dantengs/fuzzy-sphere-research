"""Read-only comparison of actual downloaded N10 scalar-extension spectra.
Match (sA,sB,L,C2 integer) energy clusters, never global row ordinals.
No eigenvector/subspace equivalence is inferred from these scalar outputs.
"""
import csv, hashlib, json, math, re, tomllib
from collections import defaultdict, Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parent
NEW=ROOT/'results/hiscalar_3334/N10'
TOL=1e-7
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(p):
    with Path(p).open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def load(p,old=False):
    out=[];counts=Counter()
    for ordinal,r in enumerate(table(p),1):
        block=tuple(int(r[k]) for k in ('sA','sB','L'));counts[block]+=1
        c=float(r['C2_expectation' if old else 'C2']);E=float(r['energy'])
        assert math.isfinite(E) and abs(c-round(c))<1e-5
        out.append(dict(block=block,block_index=counts[block],file_ordinal=ordinal,energy=E,C2=c,C2_integer=round(c),
            H_residual=float(r['H_residual' if old else 'H_res']),C2_residual=float(r['C2_residual' if old else 'C2_res']),
            X=None if old else int(r['X'])))
    return out
def group(rows,key):
    g=defaultdict(list)
    for r in rows:g[key(r)].append(r)
    return g
def span(rows):return dict(count=len(rows),Emin=min(r['energy'] for r in rows),Emax=max(r['energy'] for r in rows)) if rows else dict(count=0)
def main():
    old=load(ROOT/'inputs/N10/raw_spectrum_h.tsv',True);new=load(NEW/'spectrum.tsv')
    assert len(old)==599 and len(new)==220
    coverage=(ROOT/'inputs/N10/coverage_h.txt').read_text();baseline_g=float(re.search(r'N=10 g=([0-9.]+)',coverage)[1])
    tune=tomllib.loads((NEW/'tune/selected_g.toml').read_text());assert baseline_g==tune['g']==.9437
    groups=defaultdict(list)
    for side,rs in (('old',old),('new',new)):
        for r in rs:groups[(*r['block'],r['C2_integer'])].append((r['energy'],side,r))
    matches=[];unmatched_old=[];added=[];degeneracy_notes=[]
    for key,entries in sorted(groups.items()):
        clusters=[]
        for entry in sorted(entries,key=lambda x:x[0]):
            if not clusters or entry[0]-clusters[-1][0][0]>TOL:clusters.append([])
            clusters[-1].append(entry)
        for cluster in clusters:
            a=sorted([r for E,s,r in cluster if s=='old'],key=lambda r:r['energy']);b=sorted([r for E,s,r in cluster if s=='new'],key=lambda r:r['energy'])
            n=min(len(a),len(b))
            if len(a)>1 or len(b)>1:degeneracy_notes.append(dict(group=key,old_multiplicity=len(a),new_multiplicity=len(b),energies=[e for e,s,r in cluster]))
            for x,y in zip(a[:n],b[:n]):
                matches.append(dict(block=key[:3],C2=key[3],old_index=x['block_index'],new_index=y['block_index'],X=y['X'],old_energy=x['energy'],new_energy=y['energy'],delta_E=y['energy']-x['energy'],delta_C2=y['C2']-x['C2'],old_H_residual=x['H_residual'],new_H_residual=y['H_residual'],old_C2_residual=x['C2_residual'],new_C2_residual=y['C2_residual']))
            unmatched_old.extend(a[n:]);added.extend(b[n:])
    assert len(matches)==37 and len(added)==183 and len(unmatched_old)==562
    old_blocks=group(old,lambda r:r['block']);new_blocks=group(new,lambda r:r['block'])
    blocks=[]
    for block,rs in sorted(old_blocks.items()):
        ms=[m for m in matches if m['block']==block];ns=new_blocks.get(block,[]);om=[r for r in unmatched_old if r['block']==block];ad=[r for r in added if r['block']==block]
        extra='L1 X+ target was separately extended to requested450; target energies not downloaded, so common target-state matches are not counted here.' if block==(0,0,1) else 'One C2=0 stress anchor was separately recomputed by tuning; the full L2 source window was not requested.' if block==(0,0,2) else 'No additional target/tuning coverage identified from this task configuration.'
        blocks.append(dict(block=block,baseline=span(rs),new=span(ns),matched=len(ms),baseline_not_recomputed_in_source_spectrum=span(om),new_not_in_baseline=span(ad),scope='not_requested_in_new_source_spectrum' if not ns else 'selective_source_window',separate_stage_coverage=extra,max_abs_delta_E=max([abs(x['delta_E']) for x in ms],default=None)))
    channels=[]
    allkeys=sorted(set((*r['block'],r['C2_integer']) for r in old+new))
    for key in allkeys:
        a=[r for r in old if (*r['block'],r['C2_integer'])==key];b=[r for r in new if (*r['block'],r['C2_integer'])==key];c=[r for r in added if (*r['block'],r['C2_integer'])==key];missing=[r for r in unmatched_old if (*r['block'],r['C2_integer'])==key]
        channels.append(dict(block=key[:3],C2=key[3],baseline=span(a),new=span(b),added=span(c),old_not_recomputed=span(missing)))
    ground=min((r for r in old if r['block']==(0,0,0) and r['C2_integer']==0),key=lambda r:r['energy'])
    stress=min((r for r in old if r['block']==(0,0,2) and r['C2_integer']==0),key=lambda r:r['energy'])
    current=min((r for r in old if r['block']==(0,1,1) and r['C2_integer']==3),key=lambda r:r['energy'])
    baseE=dict(ground=ground['energy'],stress=stress['energy'],current=current['energy']);newE=tune['energies']
    F=lambda e:2*(e['stress']-e['ground'])/(e['current']-e['ground'])-3
    alpha=2/(newE['current']-newE['ground']);Fnew=F(newE);Fold=F(baseE)
    assert abs(Fnew-tune['F'])<1e-12 and abs(Fnew-Fold)<1e-12
    tuning=dict(g=tune['g'],baseline_g=baseline_g,F_definition='2*(E_stress-E0)/(E_current-E0)-3',baseline_energies=baseE,new_tune_energies=newE,
        delta_energies={k:newE[k]-baseE[k] for k in baseE},baseline_F=Fold,new_F_recomputed=Fnew,stored_F=tune['F'],alpha_from_current=alpha,
        scaled_stress_gap=alpha*(newE['stress']-newE['ground']),scaled_current_gap=2.0,
        g_changed_from_baseline=False,bracket=tune['bracket'],bracket_width=tune['bracket_width'],point_count=tune['physical_points'],points=tune['points'],
        continuity_overlap_receipt=tune['continuity_overlaps'],independent_final_energy_difference_receipt=tune['final_energy_difference'],scope=tune['claim'],
        stress_note='Stress anchor comes from separate tune solve; (0,0,L2) is absent from new220-state source spectrum.')
    summary=table(NEW/'summary.tsv');summary_map={(int(r['sA']),int(r['sB']),int(r['L']),int(r['index'])):r for r in summary}
    for r in new:
        s=summary_map[(*r['block'],r['block_index'])];assert float(s['energy'])==r['energy'] and float(s['C2'])==r['C2']
    stages=table(NEW/'stages_targets.tsv');target_stages=[dict(label=r['label'],detail=r['detail'],wall_s=float(r['wall_s'])) for r in stages]
    even=[r for r in new if r['block']==(0,0,0) and r['X']==1];odd=[r for r in new if r['block']==(0,0,0) and r['X']==-1]
    inside_old_range=[r for r in added if r['energy']<=max(x['energy'] for x in old_blocks[r['block']])+TOL]
    result=dict(status='matched_scalar_spectral_data_agree_selective_extension_not_full_reproduction',N=10,g=baseline_g,
        baseline_states=len(old),baseline_blocks=len(old_blocks),new_source_states=len(new),new_source_blocks=len(new_blocks),matched_states=len(matches),new_states_relative_to_supplied_baseline=len(added),old_states_not_in_new_source_spectrum=len(unmatched_old),
        omitted_source_block_count=len(set(old_blocks)-set(new_blocks)),omitted_source_block_states=sum(len(rs) for b,rs in old_blocks.items() if b not in new_blocks),
        max_abs_delta_E=max(abs(m['delta_E']) for m in matches),max_abs_delta_C2=max(abs(m['delta_C2']) for m in matches),
        max_new_H_residual=max(r['H_residual'] for r in new),max_new_C2_residual=max(r['C2_residual'] for r in new),
        max_baseline_H_residual=max(r['H_residual'] for r in old),max_baseline_C2_residual=max(r['C2_residual'] for r in old),
        matching_method='Same(sA,sB,L), C2 rounded only within1e-5, complete energy clusters of span<=1e-7; sorted matching only inside each matched cluster, multiplicities retained. No global ordinal matching.',
        matching_energy_tolerance=TOL,degenerate_cluster_notes=degeneracy_notes,block_comparison=blocks,channel_comparison=channels,matched_state_pairs=matches,added_states=added,baseline_states_not_recomputed=unmatched_old,
        added_states_inside_old_block_energy_range=inside_old_range,
        selective_parity_scope=dict(even=span(even),odd=span(odd),source_window_warning='200 X+ states and8 X- states do not form a complete global208-state lowest prefix. Source scalar symmetry sectors were selectively extended; missing X- states remain in the old baseline.'),
        tuning=tuning,target_stage_evidence=target_stages,summary_delta_nan_count=sum(math.isnan(float(r['delta'])) for r in summary),
        provenance_notes=['The computation/tuning receipt is v0.1.12, while regenerated manifest/physics summary is v0.1.13; these versions must be kept distinct.',
        'Only supplied TSV/TOML data and source code were read. No large eigenvectors, hashes of absent binary checkpoint payloads, or subspace overlaps were independently verified.',
        'New raw C2=0 eigenstates are not automatically new primaries. KK/OPE projected towers are a separate comparison.',
        'The L1 X+ target expansion k200->300->450 plus independent check is visible in stage logs; target eigenvalues/vectors were not supplied in the source-spectrum TSV and are not counted as220 source states. Thus562 old states absent from the new SOURCE table must not be described as562 states never recomputed in any stage: L1 target and L2 stress-anchor computations also occurred.',
        'g remains exactly0.9437; finite-N stress/current-gap matching is not evidence of a newly shifted coupling or a continuum critical point.'],
        input_sha256={p.relative_to(ROOT).as_posix():sha(p) for p in [ROOT/'inputs/N10/raw_spectrum_h.tsv',ROOT/'inputs/N10/coverage_h.txt',NEW/'spectrum.tsv',NEW/'summary.tsv',NEW/'manifest.toml',NEW/'tune/selected_g.toml',NEW/'stages_targets.tsv',ROOT/'results/hiscalar_3334/hi_N10.toml']},script_sha256=sha(__file__))
    (ROOT/'spectrum_comparison.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({k:result[k] for k in ('status','matched_states','new_states_relative_to_supplied_baseline','old_states_not_in_new_source_spectrum','max_abs_delta_E','max_abs_delta_C2','max_new_H_residual','max_new_C2_residual','tuning')},indent=2))
if __name__=='__main__':main()
