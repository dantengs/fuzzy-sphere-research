"""Aggregate disjoint full-chain timing buckets, paired validation, and precision controls."""
from statistics import mean
from pathlib import Path
from verify import root, paths, js, dump


def metrics(folder):
    t=js(folder/'trial.json')
    x=t['timers']
    sampled=x['warmup']+x['production']
    rest=t['elapsed']-sampled-x['measure']
    r=dict(total=t['elapsed'],warmup=x['warmup'],production=x['production'],sample=sampled,
           measure=x['measure'],green=x['green'],singlet=x['singlet'],misc=rest)
    if 'spin' in x:
        r.update(layer=x['layer_batch'],sample_other=sampled-x['layer_batch'],
                 spin=x['spin'],equal_and_other=x['measure']-x['spin']-x['singlet']-x['green'])
    return r


def profile(folder):
    obj=js(folder/'profile.json')
    data=obj['timers']
    assert obj['paired']['passed'] and all(obj['exact'].values())
    total=obj['metadata']['elapsed_s']
    def val(k):
        return data.get(k,[0,0,0])[1]
    def both(k):
        return sum(val(phase+'/sweep'+k) for phase in ('warmup','production'))
    def meas(k):
        return val('measure/measurement'+k)
    r=dict(back=both('/back'),advance=both('/advance'),overlap=both('/overlap'),mix=both('/mix'),
           bridge=both('/bridge'),layer=both('/layer'))
    r['other_sample']=both('')-sum(r.values())
    g=dict(history=meas('/green/history'),cuts=meas('/green/cuts'),
           interval=meas('/green/interval'),dd=meas('/green/dd'))
    g['other_green']=meas('/green')-sum(g.values())
    r.update(g)
    r.update(wick=meas('/singlet/wick_nb'),other_singlet=meas('/singlet')-meas('/singlet/wick_nb'),
             spin=meas('/spin'),equal=meas('/equal'),
             other_meas=meas('')-meas('/green')-meas('/singlet')-meas('/spin')-meas('/equal'),
             misc=total-both('')-meas(''))
    assert min(r.values())>=0. and abs(sum(r.values())-total)<1e-7
    counts={k:sum(data[f'{phase}/sweep/{k}'][0] for phase in ('warmup','production'))
            for k in ('layer','advance','overlap','mix','bridge')}
    L=obj['metadata']['slices']
    sweeps=obj['metadata']['total_sweeps']
    for k,per in dict(layer=2*L,advance=4*L+4,overlap=6*L,mix=3*L,bridge=1).items():
        assert counts[k]==sweeps*per
    return dict(total=total,buckets=r,counts=counts,sample=both(''),measure=meas(''),
                green=meas('/green'),singlet=meas('/singlet'),warmup=val('warmup/sweep'),
                production=val('production/sweep'))


def detailed(i):
    x=js(root/f'diag_{i}.json')
    parts=x['blas_s']
    return dict(layer=x['layer_s'],svd=parts['gesdd'],qr=parts['geqrf']+parts['ungqr'],
        lu=parts['getrf'],gemm=parts['gemm'],remaining=x['remaining'],total=x['timed_s'],
        plain=x['plain_s'])


def case(i):
    folders=paths(i)
    x=js(root/f'verification_{i}.json')
    assert x['passed']
    r={k:metrics(folders[k]) for k in ('current','sampler','both','guard','repeat','mean','rep_mean')}
    guard=js(root/'mean'/f'case{i}_guard.json')
    assert guard['rows']==x['components']//22
    result=dict(i=i,n=x['n'],chains=x['chain_ids'],profile=profile(folders['profile']),timing=r,
        diag=detailed(i),guard=guard,counts={k:x[k] for k in ('decisions','collective','collective_accepted','components')},
        min_margin=js(folders['both']/'trial.json')['proof']['margin'],
        dd=x['meta']['current']['dd_chain_measurements'],
        max_scaled={k:v['max_scaled'] for k,v in x['checks'].items()},
        max_abs={k:v['max_abs'] for k,v in x['checks'].items()})
    return result


def average(rows):
    return {k:mean(row[k] for row in rows) for k in rows[0]}


def size(rows):
    t={kind:average([r['timing'][kind] for r in rows]) for kind in rows[0]['timing']}
    base,fast,full,guard,repeat=[t[k] for k in ('current','sampler','both','mean','rep_mean')]
    prof=average([{k:v for k,v in r['profile'].items() if k not in ('buckets','counts')} for r in rows])
    prof['buckets']=average([r['profile']['buckets'] for r in rows])
    prof['pct']={k:100*v/prof['total'] for k,v in prof['buckets'].items()}
    diag=average([r['diag'] for r in rows])
    ratio=dict(sampler=base['total']/fast['total'],measurement=fast['total']/full['total'],
           combined=base['total']/full['total'],sample_kernel=base['sample']/fast['sample'],
           measurement_kernel=fast['measure']/full['measure'],meas_only_model=base['total']/(base['total']-base['measure']+full['measure']),
           meas_zero=base['total']/(base['total']-base['measure']),
           next_meas_zero=full['total']/(full['total']-full['measure']),
           next_meas_half=full['total']/(full['total']-.5*full['measure']),
           guard_pair=guard['total']/repeat['total'],guard_direct=base['total']/guard['total'],
           paired_guard_estimate=(base['total']/full['total'])*(repeat['total']/guard['total']))
    return dict(n=rows[0]['n'],timing=t,profile=prof,ratios=ratio,diag=diag,
           guard_refined=sum(r['guard']['refined'] for r in rows),guard_total=sum(r['guard']['rows'] for r in rows),
           raw_counts={k:sum(r['counts'][k] for r in rows) for k in rows[0]['counts']},
           sample_pct=100*base['sample']/base['total'],measure_pct=100*base['measure']/base['total'],
           profile_delta_pct=100*(prof['total']/base['total']-1.),
           native_sweep_pct={k:100*v/diag['total'] for k,v in diag.items() if k not in ('total','plain')})


def precision():
    items=[]
    for i in range(7):
        f=f'precision_{i}.json'
        a=js(root/f)
        b=js(root/'mean'/'fixed_pairs'/f)
        c=js(root/'guarded'/f)
        assert a['passed'] and b['passed'] and c['passed']
        assert a['selected_pair']==b['selected_pair'] and a['current']==b['current']
        assert a['source_sha256']==b['source_sha256']==c['source_sha256']
        err=lambda d:max((x['max_scaled'],k) for k,x in d['vs80'].items())
        items.append(dict(n=a['n'],chain=a['chain'],step=a['sweep'],condition=a['stored_condition'],
            pair=a['selected_pair'],current=err(a['current']),both=err(a['both']),guard=err(b['both']),
            first_guard_worst=err(c['both']),first_guard_selected=c['selected_pair'],
            delta_precision=max(x['max_scaled'] for x in b['precision_delta'].values())))
    return items


if __name__=='__main__':
    rows=[case(i) for i in range(4)]
    worst=[js(root/'mean'/f'worst_{i}.json') for i in range(4)]
    assert all(c['passed'] for c in worst)
    summary=dict(cases=rows,by_size=[size(rows[i::2]) for i in range(2)],precision=precision(),worst=worst)
    dump(root/'summary.json',summary)
    for d in summary['by_size']:
        print(d['n'])
        print('totals', {k:round(v['total'],3) for k,v in d['timing'].items()})
        print('ratios', {k:round(v,4) for k,v in d['ratios'].items()})
        print('profile %', {k:round(v,3) for k,v in d['profile']['pct'].items()})
        print('native sweep %', {k:round(v,3) for k,v in d['native_sweep_pct'].items()})
