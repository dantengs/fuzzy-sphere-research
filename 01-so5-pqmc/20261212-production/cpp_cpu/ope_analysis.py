"""Chain-correlated OPE analysis with termwise, anchorwise VEV subtraction.

No products of mode sums or anchor averages are used in disconnected terms.
The default multiplies separately pooled marginals in each jackknife sample.
Optional pairwise products exclude the same chain. With fixed independent-chain
weights this is an unbiased product estimator; importance-weight ratio bias
itself is not removed. The same omitted chain is used in every denominator.
"""
import math
import numpy as np
from so5_sphere_qmc._xfloat import (xf_sum_vec,xf_sum_products,xf_to_float,
    xf_div,xf_mul,xf_sqrt,xf_from_float,xf_from_dyadic,xf_dyadic_parts,xf_sum_1d,
    xf_weighted_mean_and_loo,jackknife_mean_se,xf_chain_weights)
from .ope import (CompiledTriplePlan,Triple1Body,TripleSpinRaisingPure,
    TripleSpinRaisingPairSinglet,TriplePluginOperator,parse_triple_spec,
    triple_spec,normalization_pairs,required_two_point_operators)


def reduce_weighted_xf(values, weights, *, numerators=True):
    """Return chain weight, numerator XF pairs and means for sample-first data."""
    from .wrapper import load_lib, ptr
    values = np.ascontiguousarray(values, dtype=np.float64)
    weights = np.ascontiguousarray(weights, dtype=np.float64)
    if weights.ndim != 2 or values.ndim < 2 or values.shape[:2] != weights.shape:
        raise ValueError('values must start with the weights sample/chain shape')
    if not np.isfinite(weights).all() or np.any(weights < 0):
        raise ValueError('weights must be finite and nonnegative')
    samples, chains = weights.shape
    shape = values.shape[2:]
    stride = math.prod(shape)
    if min(chains, stride) < 1 or max(samples, chains, stride) > np.iinfo(np.int32).max:
        raise ValueError('weighted reduction dimensions exceed the native ABI')
    wm = np.empty(chains)
    we = np.empty(chains, np.int64)
    means = np.empty((chains,) + shape)
    sums = np.empty_like(means) if numerators else None
    exps = np.empty(means.shape, np.int64) if numerators else None
    try:
        lib = load_lib()
    except OSError:
        # Portable analysis can use the reference reducer when the loader
        # cannot open a native library. Errors from an executing kernel propagate.
        lib = None
    if lib is not None:
        lib.dq_reduce_weighted_xf(samples, chains, stride,
            *map(ptr, (weights, values, wm, we)),
            ptr(sums) if numerators else None, ptr(exps) if numerators else None, ptr(means))
    else:
        for chain in range(chains):
            w = weights[:, chain]
            wm[chain], we[chain] = xf_sum_vec(w)
            for index in np.ndindex(shape):
                v = values[(slice(None), chain) + index]
                if not np.isfinite(v[w > 0]).all():
                    raise ValueError('positive-weight values must be finite')
                value = xf_sum_products(w, v)
                if numerators:
                    sums[(chain,) + index], exps[(chain,) + index] = value
                means[(chain,) + index] = (xf_to_float(xf_div(value, (wm[chain], int(we[chain]))))
                                           if wm[chain] > 0 else np.nan)
    return wm, we, sums, exps, means


def aggregate_ope(corr,weights,triples,mapping=None,n=None,*,plan,slices=None,
                  dt=None,pair_data=None,**metadata):
    """Aggregate [sample,chain,triple,3,width] into chain XF sufficient sums.

    Rows are three-point, middle one-point, outer two-point. One-body auxiliary
    columns preserve each complex middle and signed outer marginal separately.
    ``pair_data`` must describe the identical sweeps/chains, in explicit pair
    order, with ``pairs`` and ordinary ``means_2pt`` / endpoint dictionaries.
    """
    corr=np.asarray(corr,float); weights=np.asarray(weights,float)
    triples=[tuple(map(int,t)) for t in triples]
    if corr.ndim!=5 or corr.shape[:2]!=weights.shape or corr.shape[2:]!=(len(triples),3,plan.width):
        raise ValueError('expected raw OPE shape (samples,chains,triples,3,plan.width)')
    if len(set(triples))!=len(triples): raise ValueError('triples must be unique')
    if any(not 0<=a<=b<=c or slices is not None and c>slices for a,b,c in triples):
        raise ValueError('invalid chronological triple')
    return aggregate_ope_reduced(reduce_weighted_xf(corr, weights), len(corr), triples,
        n=n, plan=plan, slices=slices, dt=dt, pair_data=pair_data, **metadata)


def aggregate_ope_reduced(reduced, count, triples, *, plan, n=None, slices=None,
                          dt=None, pair_data=None, **metadata):
    """Build the public OPE schema from native sufficient statistics."""
    wm, we, sums, exps, means = reduced
    chains = len(wm)
    groups={}
    for i,(a,b,c) in enumerate(triples): groups.setdefault((b-a,c-b),[]).append(i)
    keys=sorted(groups)
    out=dict(n=plan.n if n is None else int(n),slices=slices,dt=dt,
        triples=[list(t) for t in triples],lag_pairs=[list(k) for k in keys],
        triple_groups=[groups[k] for k in keys],count=int(count),
        chain_weights_xf=(wm,we),chain_weights=np.array([xf_to_float((m,int(e))) for m,e in zip(wm,we)]),
        raw_means_by_triple=means,triple_sums_xf=(sums,exps),
        triple_plan_fingerprint=plan.fingerprint,triple_specs=[triple_spec(s) for s in plan.specs],
        channel_layout=list(plan.layout),pair_data=pair_data,
        marginal_semantics='scalar columns are descriptive; one-body disconnected terms use complex term auxiliaries')
    out.update(metadata)
    for row,key in enumerate(('means_3pt','means_1pt_mid','means_2pt_outer')):
        out[key]={}
        for op,(name,start,width) in zip(plan.specs,plan.layout):
            values=means[:,:,row,start:start+width].reshape((chains,len(triples))+op.output_shape) if isinstance(op,TriplePluginOperator) else means[:,:,row,start]
            out[key][name]=np.stack([_anchor_mean(values[:,groups[k]]) for k in keys],axis=1) if keys else values[:,:0]
    return out


def _anchor_mean(values):
    """Average along the anchor axis, including finite norms near DBL_MAX."""
    if values.shape[1] == 1:
        return values[:, 0]
    with np.errstate(over='ignore', invalid='ignore'):
        answer = values.mean(axis=1)
    bad = ~np.isfinite(answer) & np.isfinite(values[:, 0])
    if bad.any():
        rows = np.moveaxis(values, 1, -1)
        count = xf_from_float(values.shape[1])
        for index in np.argwhere(bad):
            key = tuple(index)
            if np.isfinite(rows[key]).all():
                answer[key] = xf_to_float(xf_div(xf_sum_vec(rows[key]), count))
    return answer


def _pool(means,weights,sums=None):
    """Pooled and same-chain-deletion means, retaining XF numerators."""
    a=np.asarray(means,float); chains=len(a); shape=a.shape[1:]
    wm,we=weights
    if sums is None:
        m=np.zeros_like(a); e=np.zeros_like(a,dtype=np.int64)
        for c in range(chains):
            for idx in np.ndindex(shape):
                val=xf_mul((wm[c],int(we[c])),xf_from_float(a[(c,)+idx])) if wm[c] else (0.,0)
                m[(c,)+idx],e[(c,)+idx]=val
    else: m,e=sums
    if chains>=2 and np.count_nonzero(wm)>=2:
        value,_,loo,*_=xf_weighted_mean_and_loo(wm,we,m.reshape(chains,-1),e.reshape(chains,-1))
        return value.reshape(shape),loo.reshape((chains,)+shape)
    total=xf_sum_1d(wm,we)
    if not total[0]: raise ValueError('nonpositive total chain weight')
    out=np.empty(shape)
    for idx in np.ndindex(shape): out[idx]=xf_to_float(xf_div(xf_sum_1d(m[(slice(None),)+idx],e[(slice(None),)+idx]),total))
    return out,np.full((chains,)+shape,np.nan)


def _cross_stats(a,b,weights):
    """Exact dyadic independent-chain product, full and delete-one values."""
    a=np.asarray(a,complex); b=np.asarray(b,complex)
    if a.shape!=b.shape: raise ValueError('marginal shapes differ')
    chains=len(a); shape=a.shape[1:]
    wi,ew=xf_dyadic_parts(*weights)
    wi=wi.astype(object)
    full=np.empty(shape,complex); loo=np.empty((chains,)+shape,complex)
    for idx in np.ndindex(shape):
        aa=a[(slice(None),)+idx]; bb=b[(slice(None),)+idx]
        parts=[]
        for x,y,sgn,imag in ((aa.real,bb.real,1,False),(aa.imag,bb.imag,-1,False),
                              (aa.real,bb.imag,1,True),(aa.imag,bb.real,1,True)):
            xi,ex=xf_dyadic_parts(*np.frexp(np.where(np.asarray(wi!=0,bool),x,0)))
            yi,ey=xf_dyadic_parts(*np.frexp(np.where(np.asarray(wi!=0,bool),y,0)))
            wx=wi*xi; wy=wi*yi; diag=wx*wy
            sx=sum(wx); sy=sum(wy); sd=sum(diag); sw=sum(wi); sw2=sum(wi*wi)
            vals=[]
            for omit in [None]+list(range(chains)):
                xx=sx; yy=sy; dd=sd; ww=sw; ww2=sw2
                if omit is not None:
                    xx-=wx[omit]; yy-=wy[omit]; dd-=diag[omit]; ww-=wi[omit]; ww2-=wi[omit]*wi[omit]
                den=ww*ww-ww2
                vals.append(xf_to_float(xf_div(xf_from_dyadic(sgn*(xx*yy-dd),ex+ey),xf_from_dyadic(den,0))) if den>0 else np.nan)
            parts.append(np.asarray(vals)*(1j if imag else 1))
        values=sum(parts)
        full[idx]=values[0]; loo[(slice(None),)+idx]=values[1:]
    return full,loo


def _marginal_product(a,b,weights,estimator):
    if estimator=='independent_chains': return _cross_stats(a,b,weights)
    def pool_complex(v):
        r,jr=_pool(np.asarray(v).real,weights)
        i,ji=_pool(np.asarray(v).imag,weights)
        return r+1j*i,jr+1j*ji
    a,ja=pool_complex(a); b,jb=pool_complex(b)
    return a*b,ja*jb


def _report(full,loo):
    full=np.asarray(full,float); loo=np.asarray(loo,float)
    if len(loo)>1:
        jmean,se=jackknife_mean_se(loo)
        bias=(len(loo)-1)*(jmean-full)
    else: se=np.full_like(full,np.nan); bias=np.full_like(full,np.nan)
    return dict(value=full.tolist(),se=np.asarray(se).tolist(),jackknife_bias=np.asarray(bias).tolist(),
                leave_one_out=loo.tolist())


def _default_mapping(op,n):
    if isinstance(op,TripleSpinRaisingPure):
        return {'late':'ope_pure_r%d'%(op.rank1+op.rankm),'early':'ope_pure_r%d'%op.rank1,'mid':'ope_pure_r%d'%op.rankm}
    if isinstance(op,TripleSpinRaisingPairSinglet):
        mid='ope_stress' if op.singlet==3 else {'name':'ope_singlet','index':[op.singlet,op.singlet]}
        return {'late':'ope_pure_r%d'%op.rank,'early':'ope_pure_r%d'%op.rank,'mid':mid}
    if isinstance(op,Triple1Body) and op.terms is None:
        names=[x.name for x in required_two_point_operators([op],n) if not x.name.endswith('__imag')]
        return {key:[{'name':name,'scale':.5 if op.kind=='flip_diag_flip' and suffix in ('2','1') else 1.}
                     for name in names if name.startswith(op.name+'__norm_'+suffix+'_')]
                for key,suffix in (('late','2'),('early','1'),('mid','m'))}
    return None


def _selector_key(selector):
    if isinstance(selector, list):
        return ('modes', tuple(_selector_key(s) for s in selector))
    if isinstance(selector, str):
        return ('column', selector, (), 1.)
    return ('column', selector['name'], tuple(selector.get('index', ())),
            float(selector.get('scale', 1.)))


def _pair_curve(pair_data,selector,weights,connected=True,estimator='pooled',cache=None):
    """Averaged mode norm, with complex endpoint VEVs subtracted mode by mode."""
    key = (_selector_key(selector), connected, estimator)
    if cache is not None and key in cache:
        return cache[key]
    if isinstance(selector,list):
        curves=[_pair_curve(pair_data,s,weights,connected,estimator,cache) for s in selector]
        if not curves: raise ValueError('empty normalization mode list')
        result = tuple(np.mean([c[k] for c in curves],axis=0) for k in (0,1))
        if cache is not None: cache[key] = result
        return result
    name=selector if isinstance(selector,str) else selector['name']
    index=() if isinstance(selector,str) else tuple(selector.get('index',()))
    data=np.asarray(pair_data['means_2pt'][name])
    a=data[(slice(None),slice(None))+index]
    if a.ndim!=2: raise ValueError('normalization selector must select a scalar pair channel')
    full,loo=_pool(a,weights)
    if connected and name in pair_data.get('means_1pt_t2',{}):
        left=np.asarray(pair_data['means_1pt_t2'][name]); right=np.asarray(pair_data['means_1pt_t1'][name])
        if index:
            left=left[...,index[0]]; right=right[...,index[-1]]
        if name+'__imag' in pair_data.get('means_1pt_t2',{}):
            left=left+1j*np.asarray(pair_data['means_1pt_t2'][name+'__imag'])
            right=right+1j*np.asarray(pair_data['means_1pt_t1'][name+'__imag'])
        disc,jdisc=_marginal_product(left,right,weights,estimator)
        full=full-disc.real; loo=loo-jdisc.real
    scale=1. if isinstance(selector,str) else float(selector.get('scale',1.))
    if not np.isfinite(scale): raise ValueError('normalization scale must be finite')
    result = full*scale,loo*scale
    if cache is not None: cache[key] = result
    return result


def _safe_ratio(num,den):
    num,den=np.broadcast_arrays(np.asarray(num,float),np.asarray(den,float))
    out=np.full(num.shape,np.nan)
    valid=np.isfinite(num)&np.isfinite(den)&(den>0)
    np.divide(num,den,out=out,where=valid)
    return out


def _norm_ratio(num,late,early,mid):
    """Avoid overflowing a product of finite positive normalization factors."""
    arrays=np.broadcast_arrays(*[np.asarray(v,float) for v in (num,late,early,mid)])
    out=np.full(arrays[0].shape,np.nan)
    for idx in np.ndindex(out.shape):
        c,a,b,m=[v[idx] for v in arrays]
        if np.isfinite([c,a,b,m]).all() and min(a,b,m)>0:
            product=xf_mul(xf_mul(xf_from_float(a),xf_from_float(b)),xf_from_float(m))
            out[idx]=xf_to_float(xf_div(xf_from_float(c),xf_sqrt(product)))
    return out


def summarize_ope_correlators(data,specs=None,*,pair_data=None,normalization=None,
        midpoint_normalization='measured',midpoint_fits=None,connected=True,
        deterministic_weights=None,ward_charge=None,disconnected_estimator='pooled',
        midpoint_amplitudes=None):
    """Correlated chain jackknife for connected triples and OPE ratios.

    Ratio = C_connected/sqrt(C_late(2*right)*C_early(2*left)*A_mid).
    Measured A_mid is the connected symmetric midpoint two-point value.
    Supplied A_mid is a fixed external scalar, or {value,leave_one_out} with
    synchronized chain deletions. Fitted A_mid is the zero-time amplitude, refitted separately
    in every chain deletion, using an explicit fixed fit window if supplied.
    No normalization is inferred for custom sums/plugins: pass ``normalization``
    mapping name -> {late,early,mid}, with scalar names, lists of mode names,
    or {name,index} for array entries. Missing geometry yields unavailable ratios.
    """
    specs=data['triple_specs'] if specs is None else specs
    plan=CompiledTriplePlan(int(data['n']),specs)
    if data.get('triple_plan_fingerprint',plan.fingerprint)!=plan.fingerprint:
        raise ValueError('triple plan fingerprint mismatch')
    means=np.asarray(data['raw_means_by_triple'],float)
    chains=len(means)
    weights=xf_chain_weights(data['chain_weights_xf'],chains)
    if deterministic_weights is not None:
        # Changes only pooling weights; retain synchronized deletion identities.
        w=np.asarray(deterministic_weights,float)
        if w.shape!=(chains,) or not np.isfinite(w).all() or np.any(w<0): raise ValueError('invalid deterministic weights')
        weights=np.frexp(w)
    sums=None if deterministic_weights is not None else data.get('triple_sums_xf')
    full,loo=_pool(means,weights,sums)
    triples=[tuple(t) for t in data['triples']]
    groups=data.get('triple_groups',[[i] for i in range(len(triples))])
    pair_data=data.get('pair_data') if pair_data is None else pair_data
    if pair_data is not None:
        if 'count' in pair_data and pair_data['count']!=data.get('count',pair_data['count']):
            raise ValueError('two- and three-point data must use identical measured sweeps')
        if 'chain_weights_xf' in pair_data and deterministic_weights is None:
            pw=xf_chain_weights(pair_data['chain_weights_xf'],chains)
            if not all(np.array_equal(x,y) for x,y in zip(pw,weights)):
                raise ValueError('two- and three-point data must use identical chain weights/sweeps')
        pairs={tuple(p):i for i,p in enumerate(pair_data['pairs'])}
    if midpoint_normalization not in ('measured','fitted','supplied','none'):
        raise ValueError('midpoint_normalization must be measured, fitted, supplied or none')
    if disconnected_estimator not in ('pooled','independent_chains'):
        raise ValueError('disconnected_estimator must be pooled or independent_chains')
    pair_curve_cache = {}
    out={'lag_pairs':data.get('lag_pairs'), 'channels':{},'triple_plan_fingerprint':plan.fingerprint,
         'disconnected_estimator':disconnected_estimator,
         'normalization_convention':'late at 2*right, early at 2*left; flip norms use spin average (0.5 of spin sum); identical chain deletions',
         'midpoint_normalization':midpoint_normalization}
    def grouped(a,axis):
        return np.stack([np.take(a,indices,axis=axis).mean(axis=axis) for indices in groups],axis=axis)
    for op,(name,start,width) in zip(plan.specs,plan.layout):
        if isinstance(op,TriplePluginOperator):
            # A plugin's array shape does not define an OPE or a Ward identity.
            shaped=full[:,0,start:start+width].reshape((len(triples),)+op.output_shape)
            jshaped=loo[:,:,0,start:start+width].reshape((chains,len(triples))+op.output_shape)
            out['channels'][name]={'raw':_report(grouped(shaped,0),grouped(jshaped,1)),
                'output_shape':list(op.output_shape),'curve_kind':'raw plugin components',
                'normalization_available':False,
                'normalization_unavailable_reasons':['plugin normalization and disconnected semantics must be supplied by its analysis implementation']}
            continue
        raw=full[:,0,start]; jraw=loo[:,:,0,start]
        disc=np.zeros(len(triples)); jdisc=np.zeros((chains,len(triples)))
        if connected and isinstance(op,Triple1Body):
            value=np.zeros(len(triples),complex); jvalue=np.zeros((chains,len(triples)),complex)
            for j,(w,*_) in enumerate(plan.term_data[name]):
                col=start+1+2*j
                middle=means[:,:,1,col]+1j*means[:,:,1,col+1]
                outer=means[:,:,2,col]+1j*means[:,:,2,col+1]
                p,jp=_marginal_product(middle,outer,weights,disconnected_estimator)
                value+=w*p; jvalue+=w*jp
            disc=op.scale*(value.real if op.component=='real' else value.imag)
            jdisc=op.scale*(jvalue.real if op.component=='real' else jvalue.imag)
        elif connected and isinstance(op,TripleSpinRaisingPairSinglet):
            p,jp=_marginal_product(means[:,:,1,start],means[:,:,2,start],weights,disconnected_estimator)
            disc=op.scale*p.real; jdisc=op.scale*jp.real
        c=raw-disc; jc=jraw-jdisc
        channel=dict(raw=_report(grouped(raw,0),grouped(jraw,1)),
                     connected=_report(grouped(c,0),grouped(jc,1)),
                     disconnected=_report(grouped(disc,0),grouped(jdisc,1)))
        # Only the conserved Q=n_up-n_down insertion earns an automatic Ward label.
        explicit_charge=ward_charge.get(name) if isinstance(ward_charge,dict) else ward_charge
        is_charge=(isinstance(op,Triple1Body) and op.kind=='flip_diag_flip' and op.terms is None
                   and op.Lm==0 and op.sm==-1 and op.conjugate_sign==-1
                   and np.array_equal(np.asarray(op.valleym),np.eye(2)))
        charge=explicit_charge if explicit_charge is not None else (2.*op.scale if is_charge else None)
        if charge is not None:
            charge=float(charge)
            if not np.isfinite(charge) or charge==0: raise ValueError('ward_charge must be finite and nonzero')
            outer=full[:,2,start]; jouter=loo[:,:,2,start]
            ward=np.divide(raw,charge*outer,out=np.full_like(raw,np.nan),where=outer!=0)
            jward=np.divide(jraw,charge*jouter,out=np.full_like(jraw,np.nan),where=jouter!=0)
            channel['ward_ratio']=_report(grouped(ward,0),grouped(jward,1))
            channel['ward_calibration']='explicit charge override' if explicit_charge is not None else 'Q=n_up-n_down, neutral projection sector'
        mapping=(normalization or {}).get(name,_default_mapping(op,plan.n))
        ratio=np.full(len(triples),np.nan); jratio=np.full((chains,len(triples)),np.nan)
        reasons=[]
        if pair_data is None or mapping is None or midpoint_normalization=='none':
            reasons.append('explicit pair data or normalization mapping unavailable')
        else:
            try:
                needed_norms=('late','early') if midpoint_normalization=='supplied' else ('late','early','mid')
                norms={k:_pair_curve(pair_data,mapping[k],weights,estimator=disconnected_estimator,cache=pair_curve_cache) for k in needed_norms}
                mid_amplitude=None
                if midpoint_normalization=='supplied':
                    supplied=(midpoint_amplitudes or {})[name]
                    if isinstance(supplied,dict):
                        val=float(supplied['value']); jval=np.asarray(supplied['leave_one_out'],float)
                        if jval.shape!=(chains,): raise ValueError('supplied midpoint replicates must match chains')
                    else:
                        val=float(supplied); jval=np.full(chains,val)
                    mid_amplitude=(val,jval)
                    channel['supplied_midpoint_amplitude']=_report(val,jval)
                if midpoint_normalization=='fitted':
                    config=(midpoint_fits or {}).get(name,{})
                    selected=config.get('pair_indices',list(range(len(pairs))))
                    t=np.array([(pair_data['pairs'][i][1]-pair_data['pairs'][i][0])*float(data.get('dt') or 1) for i in selected])
                    if len(t)<2 or len(set(t))<2: raise ValueError('midpoint fit needs two distinct separations')
                    design=np.column_stack((np.ones(len(t)),-t))
                    def fit(v):
                        v=np.asarray(v)[selected]
                        if not np.isfinite(v).all() or np.any(v<=0): return np.nan
                        coeff=np.linalg.lstsq(design,np.log(v),rcond=None)[0]
                        return math.exp(coeff[0]) if coeff[1]>=0 else np.nan
                    mid_amplitude=(fit(norms['mid'][0]),np.array([fit(v) for v in norms['mid'][1]]))
                    channel['midpoint_fit_amplitude']=_report(*mid_amplitude)
                slices=data.get('slices')
                if slices is None: raise ValueError('normalization requires projection slices metadata')
                for k,triple in enumerate(triples):
                    assoc=normalization_pairs(triple,int(slices))
                    needed=('late','early','mid') if mid_amplitude is None else ('late','early')
                    if any(assoc[key] is None or assoc[key] not in pairs for key in needed):
                        reasons.append('required symmetric normalization pair unavailable at triple %d'%k); continue
                    late=norms['late'][0][pairs[assoc['late']]]; early=norms['early'][0][pairs[assoc['early']]]
                    jl=norms['late'][1][:,pairs[assoc['late']]]; je=norms['early'][1][:,pairs[assoc['early']]]
                    mid,jm=mid_amplitude if mid_amplitude is not None else (norms['mid'][0][pairs[assoc['mid']]],norms['mid'][1][:,pairs[assoc['mid']]])
                    # Reject each nonpositive norm; product evaluation uses XF.
                    ratio[k]=_norm_ratio(c[k],late,early,mid)
                    jratio[:,k]=_norm_ratio(jc[:,k],jl,je,jm)
            except (KeyError,ValueError) as exc:
                reasons.append(str(exc))
        channel['ratio']=_report(grouped(ratio,0),grouped(jratio,1))
        channel['normalization_available']=np.isfinite(grouped(ratio,0)).tolist()
        channel['normalization_unavailable_reasons']=sorted(set(reasons))
        out['channels'][name]=channel
    return out
