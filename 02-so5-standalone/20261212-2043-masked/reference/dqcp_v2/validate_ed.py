"""Same-g ED reference loading and fail-closed comparison primitives."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from . import ed,operators


def load_gscan(path,n,g,*,atol=1e-10):
    """Read fixed-g Tcc gscan_stfig5.csv; never substitute another coupling."""
    p=Path(path);raw=p.read_bytes();digest=hashlib.sha256(raw).hexdigest()
    rows=list(csv.DictReader(raw.decode('utf-8-sig').splitlines()))
    if not rows or not {'N','g','operator','E'}.issubset(rows[0]):raise ValueError('not a fixed-g ED spectrum table')
    matched=[r for r in rows if int(r['N'])==n and abs(float(r['g'])-g)<=atol]
    if not matched:return {'status':'UNRESOLVED_MISSING_FIXED_G','N':n,'g':g,'sha256':digest,'path':str(p)}
    by_name={}
    for row in matched:
        key=row['operator']
        if key in by_name:raise ValueError('ambiguous duplicate ED operator at same g')
        by_name[key]={'E':float(row['E']),'Delta':float(row['Delta']) if row.get('Delta') else None}
    if 'E0' not in by_name:return {'status':'UNRESOLVED_MISSING_E0','N':n,'g':g,'sha256':digest}
    e0=by_name['E0']['E']
    for value in by_name.values():value['gap']=value['E']-e0
    return {'status':'AVAILABLE','N':n,'g':g,'operators':by_name,'sha256':digest,'path':str(p)}


def load_tcc_reference(path,n):
    """Read g-star reference JSON, explicitly not a fixed-g scan."""
    p=Path(path);raw=p.read_bytes();doc=json.loads(raw.decode('utf8'));sizes=doc.get('sizes',{})
    row=sizes.get(str(n))
    return {'status':'AVAILABLE_GSTAR' if row is not None else 'UNRESOLVED_MISSING_N',
            'N':n,'reference':row,'sha256':hashlib.sha256(raw).hexdigest(),'path':str(p)}


def finite_theta_reference(n,g,delta,operators,theta,t1,t2,*,energy_shift=0.):
    _,h=ed.hamiltonian(n,g,0);_,ht=ed.hamiltonian(n,g,delta)
    result=ed.finite_theta_matrix(h,ht,ed.trial_vector(n),operators,theta,t1,t2,
                                  same_sector=(delta==0),energy_shift=energy_shift)
    return {'status':'AVAILABLE_EXACT_FINITE_THETA','N':n,'g':g,'delta_up':delta,
            'theta':theta,'t1':t1,'t2':t2,'correlators':result}


def exact_equal_time(n,g,theta,*,lmax=2):
    """ED E0(Theta), m² and M-averaged S_l for the fixed trial state."""
    from scipy.sparse.linalg import eigsh
    if not 0<=lmax<=min(2,n-1):raise ValueError('invalid angular cutoff')
    source,h=ed.hamiltonian(n,g,0);trial=ed.trial_vector(n)
    shift=float(eigsh(h,k=1,which='SA',return_eigenvectors=False)[0]) if len(source)>1 else float(h.toarray()[0,0])
    energy=ed.finite_theta_one_point(h,trial,h,theta,theta/2,energy_shift=shift)
    flavor=np.kron(np.diag([1.,-1.]),np.diag([1.,-1.]))
    sl=[]
    for ell in range(lmax+1):
        value=0j
        for m in range(-ell,ell+1):
            target=ed.sector_basis(n,0,m)
            single=np.kron(operators.spherical_harmonic(n,ell,m),flavor)
            o=ed.one_body_matrix(source,target,single)
            value+=ed.finite_theta_one_point(h,trial,o.conj().T@o,theta,theta/2,energy_shift=shift)
        sl.append(value/((2*ell+1)*n*n))
    if abs(energy.imag)>1e-9 or any(abs(x.imag)>1e-9 for x in sl):raise ArithmeticError('unexpected imaginary ED observable')
    return {'status':'AVAILABLE_EXACT_FINITE_THETA','N':n,'g':g,'theta':theta,
            'energy':float(energy.real),'m2':float(sl[0].real),'S_L':[float(x.real) for x in sl],
            'ground_energy':shift,'spectral_gaps_status':'UNRESOLVED_NOT_CLASSIFIED'}


def exact_singlet_anchors(n,g,theta,pairs,*,relatives=None):
    """Per-anchor connected ED singlet pair matrix; no anchor pre-averaging."""
    source,h=ed.hamiltonian(n,g,0);trial=ed.trial_vector(n)
    rel=operators.resolve_singlet_relatives(n,relatives)
    ops=[ed.pair_operator(source,operators.pair_modes(n,k)) for k in rel]
    results=[]
    for t1,t2 in pairs:
        r=ed.finite_theta_matrix(h,h,trial,ops,theta,t1,t2,same_sector=True)
        connected=r['two_point']-np.outer(r['late_one_point'],r['early_one_point'])
        results.append({'t1':t1,'t2':t2,'connected':connected,
                        'early_one_point':r['early_one_point'],'late_one_point':r['late_one_point']})
    return {'status':'AVAILABLE_EXACT_FINITE_THETA','N':n,'g':g,'theta':theta,'relative':rel,'anchors':results}


def exact_reference_grid(n,g,theta,pairs,*,relatives=None):
    """Independent finite-Theta ED for singlets and all implemented multiplets.

    Pairs are physical insertion times. The angular target sector is Lz=m;
    tensor Q00 Qlm enters delta-up=2 through an explicit delta-up=1 sector.
    Shifted exponentials are used only to avoid overflow; the common shift
    cancels from every normalized matrix element.
    """
    from scipy.sparse import eye
    from scipy.sparse.linalg import expm_multiply,eigsh
    pairs=tuple((float(a),float(b)) for a,b in pairs)
    if not pairs or any(not 0<=a<=b<=theta for a,b in pairs):raise ValueError('invalid physical anchors')
    basis,h=ed.hamiltonian(n,g,0);trial=ed.trial_vector(n)
    shift=float(eigsh(h,k=1,which='SA',return_eigenvectors=False)[0]);hs=h-shift*eye(len(basis),format='csr')
    times=sorted({0.,theta/2,*[a for a,b in pairs],*[b for a,b in pairs],
                  *[theta-a for a,b in pairs],*[theta-b for a,b in pairs]})
    states={t:(trial.astype(complex) if t==0 else expm_multiply(-t*hs,trial.astype(complex))) for t in times}
    z=float(np.vdot(states[theta/2],states[theta/2]).real)
    rel=operators.resolve_singlet_relatives(n,relatives)
    sop=[ed.pair_operator(basis,operators.pair_modes(n,k)) for k in rel]
    ref_s=np.empty((len(pairs),len(rel),len(rel)),complex);ref_e=np.empty((len(pairs),len(rel)),complex);ref_l=np.empty_like(ref_e)
    for idx,(t1,t2) in enumerate(pairs):
        right=states[t1];left=states[theta-t2];lag=t2-t1
        r=np.stack([o@right for o in sop],axis=1);l=np.stack([o@left for o in sop],axis=1)
        propagated=r if lag==0 else expm_multiply(-lag*hs,r)
        ref_s[idx]=l.conj().T@propagated/z
        ref_e[idx]=[np.vdot(states[theta-t1] if theta-t1 in states else expm_multiply(-(theta-t1)*hs,trial),o@right)/z for o in sop]
        ref_l[idx]=[np.vdot(left,o@(states[t2] if t2 in states else expm_multiply(-t2*hs,trial)))/z for o in sop]
    connected=ref_s-np.einsum('pi,pj->pij',ref_l,ref_e)
    channels={};sector_cache={};spin0=np.array([[0.,1.],[0.,0.]])
    def get_sector(delta,m):
        key=(delta,m)
        if key not in sector_cache:
            bs,hh=ed.hamiltonian(n,g,delta,lz=m)
            sector_cache[key]=(bs,hh-shift*eye(len(bs),format='csr'))
        return sector_cache[key]
    defs=(('phi_perp',0,True),('dphi',1,True),('ddphi',2,True),('current_J',1,False),('dJ',2,False),('tensor_T',0,True),('dT',1,True))
    for name,ell,valley in defs:
        if ell>=n:continue
        values=np.zeros(len(pairs),complex)
        for m in range(-ell,ell+1):
            mid,hm=get_sector(1,m)
            coefficient=np.kron(operators.spherical_harmonic(n,ell,m),np.kron(spin0,np.diag([1.,-1.]) if valley else np.eye(2)))
            op=ed.one_body_matrix(basis,mid,coefficient);target_h=hm
            if name in ('tensor_T','dT'):
                target,target_h=get_sector(2,m)
                a=np.kron(operators.spherical_harmonic(n,0,0),np.kron(spin0,np.diag([1.,-1.])))
                op=ed.one_body_matrix(mid,target,a)@op
            if target_h.shape[0]==0:continue
            for i,(t1,t2) in enumerate(pairs):
                r=op@states[t1];l=op@states[theta-t2];lag=t2-t1
                values[i]+=np.vdot(l,r if lag==0 else expm_multiply(-lag*target_h,r))/z/(2*ell+1)
        channels[name]=values
    _,a=operators.one_body_channel(n,'phi_para');op=ed.one_body_matrix(basis,basis,a)
    values=[];one_e=[];one_l=[]
    for t1,t2 in pairs:
        r=op@states[t1];l=op@states[theta-t2];lag=t2-t1
        values.append(np.vdot(l,r if lag==0 else expm_multiply(-lag*hs,r))/z)
        s2=states.get(t2);s1l=states.get(theta-t1)
        if s2 is None:s2=expm_multiply(-t2*hs,trial)
        if s1l is None:s1l=expm_multiply(-(theta-t1)*hs,trial)
        one_e.append(np.vdot(s1l,r)/z);one_l.append(np.vdot(states[theta-t2],op@s2)/z)
    channels['phi_para']=np.asarray(values)
    return {'status':'AVAILABLE_EXACT_FINITE_THETA','relative':rel,'singlet_raw':ref_s,'singlet_connected':connected,
            'singlet_early':ref_e,'singlet_late':ref_l,'channels_raw':channels,
            'phi_para_early':np.asarray(one_e),'phi_para_late':np.asarray(one_l),'energy_shift':shift}


def singlet_diagnostics(blocks,chain_ids,pairs,dt,*,fit_window=None,operator_index=None,
                        training_chain_ids=None,gevp_times=None,deterministic_weights=True,
                        gevp_indices=None,required_gevp_rank=None,include_diff=False):
    """Conditional raw/exp+c/GEVP and paired B3-B2 from raw chain sums.

    Windows and split are supplied by the caller; missing or failed analyses
    remain UNRESOLVED. No finite-dt/Theta or lowest-state certification is
    inferred from these diagnostics.
    """
    from .correlators import connected_whole_chain
    from .analysis import fit_connected,heldout_gevp
    ids=tuple(chain_ids);first=blocks['B1'];pairs=tuple(tuple(x) for x in pairs)
    sums={key:sum(blocks[b][key] for b in ('B1','B2','B3')) for key in
          ('weight_numerator','one_numerator','late_one_numerator','two_numerator')}
    unique_times=tuple(sorted({t for p in pairs for t in p}));lookup={t:i for i,t in enumerate(unique_times)}
    pair_idx=tuple((lookup[a],lookup[b]) for a,b in pairs)
    lag_values=tuple(sorted({b-a for a,b in pairs}));times=np.array(lag_values,float)*dt
    def group(matrix):
        # last three axes: pair, late operator, early operator
        return np.stack([np.mean(matrix[...,np.array([j-i==lag for i,j in pairs]),:,:],axis=-3)
                         for lag in lag_values],axis=-3)
    def conn(data):
        return connected_whole_chain(data['two_numerator'],data['one_numerator'],data['weight_numerator'],
                                     pair_idx,late_one_numerator=data['late_one_numerator'],deterministic_weights=deterministic_weights)
    total=conn(sums);central=group(total['connected']);loo=group(total['loo'])
    selected=tuple(range(central.shape[-1])) if gevp_indices is None else tuple(gevp_indices)
    if not selected or len(set(selected))!=len(selected) or any(not isinstance(i,int) or i<0 or i>=central.shape[-1] for i in selected):raise ValueError('invalid GEVP subspace')
    if required_gevp_rank is not None and (not isinstance(required_gevp_rank,int) or not 1<=required_gevp_rank<=len(selected)):raise ValueError('invalid required GEVP rank')
    def select(mat):return np.take(np.take(mat,selected,axis=-2),selected,axis=-1)
    b2=conn(blocks['B2']);b3=conn(blocks['B3']);drift=group(b3['connected']-b2['connected'])
    drift_reps=group(b3['loo']-b2['loo']);drift_mean=drift_reps.mean(axis=0)
    drift_se=np.sqrt((len(ids)-1)/len(ids)*np.sum(np.abs(drift_reps-drift_mean)**2,axis=0))
    result={'times':times,'paired_B3_minus_B2':{'difference':drift,'se':drift_se,
            'status':'CONDITIONAL_FIXED_EQUAL_ANCHOR_WEIGHTS'},
            'raw':{'status':'UNRESOLVED_NO_PREDECLARED_WINDOW'},
            'exp+c':{'status':'UNRESOLVED_NO_PREDECLARED_WINDOW'},
            'gevp':{'status':'UNRESOLVED_NO_PREDECLARED_TRAINING_SPLIT'},
            'gevp_subspace_indices':selected}
    if fit_window is not None and operator_index is not None:
        if not 0<=operator_index<central.shape[-1]:raise ValueError('invalid singlet operator index')
        for label,model in (('raw','raw'),('exp+c','exp+c')):
            try:
                val=fit_connected(times,central[:,operator_index,operator_index],fit_window,model=model)
                reps=[fit_connected(times,x[:,operator_index,operator_index],fit_window,model=model) for x in loo]
                if val.value is not None and all(x.value is not None for x in reps):
                    x=np.array([v.value for v in reps]);se=np.sqrt((len(x)-1)/len(x)*np.sum((x-x.mean())**2))
                    result[label]={'status':'CONDITIONAL','value':val.value,'se':float(se),'model':val.diagnostics}
                else:result[label]={'status':'UNRESOLVED_FIT_OR_JACKKNIFE'}
            except (ValueError,FloatingPointError,np.linalg.LinAlgError):result[label]={'status':'UNRESOLVED_FIT_OR_WINDOW'}
    if training_chain_ids is not None and gevp_times is not None and fit_window is not None:
        train=tuple(training_chain_ids);valid=tuple(i for i in ids if i not in set(train))
        if len(train)>=3 and len(valid)>=3 and set(train).issubset(ids) and len(set(train))==len(train):
            def subset(indices):return {k:v[indices] for k,v in sums.items()}
            it=np.array([ids.index(i) for i in train]);iv=np.array([ids.index(i) for i in valid])
            tc=conn(subset(it));vc=conn(subset(iv));ta=select(group(tc['connected']));va=select(group(vc['connected']))
            def transform(x,diff):return x[:-1]-x[1:] if diff else x
            for label,diff in (('gevp',False),('gevp_diff_diagnostic',True)):
                if diff and not include_diff:continue
                time_fit=times[:-1] if diff else times
                def fit(a,b,ai,bi):return heldout_gevp(time_fit,transform(a,diff),transform(b,diff),train_ids=ai,validation_ids=bi,
                                t0=gevp_times[0],td=gevp_times[1],fit_window=fit_window)
                try:
                    val=fit(ta,va,train,valid);tr=[];vr=[]
                    for i,x in enumerate(tc['loo']):tr.append(fit(select(group(x)),va,train[:i]+train[i+1:],valid))
                    for i,x in enumerate(vc['loo']):vr.append(fit(ta,select(group(x)),train,valid[:i]+valid[i+1:]))
                    rank=val.diagnostics.get('rank')
                    if val.value is not None and (required_gevp_rank is None or rank==required_gevp_rank) and all(r.value is not None for r in tr+vr) and all(r.diagnostics.get('rank')==rank for r in tr+vr):
                        ta0=np.array([x.value for x in tr]);va0=np.array([x.value for x in vr])
                        var=(len(ta0)-1)/len(ta0)*np.sum((ta0-ta0.mean())**2)+(len(va0)-1)/len(va0)*np.sum((va0-va0.mean())**2)
                        result[label]={'status':'CONDITIONAL','value':val.value,'se':float(np.sqrt(var)),'model':val.diagnostics,
                                       'subspace_indices':selected,'role':'diagnostic_difference' if diff else 'heldout_raw'}
                    else:result[label]={'status':'UNRESOLVED_GEVP_OR_JACKKNIFE','subspace_indices':selected,'central_rank':rank}
                except (ValueError,FloatingPointError,np.linalg.LinAlgError):result[label]={'status':'UNRESOLVED_GEVP_OR_WINDOW','subspace_indices':selected}
    return result


def compare(estimate,error,reference,*,max_abs_bias,gate_status):
    """Numerical comparison is not a pass without independently passed gates."""
    if any(v is None or not np.isfinite(v) for v in (estimate,error,reference,max_abs_bias)) or error<=0 or max_abs_bias<=0:
        return {'status':'UNRESOLVED_MISSING_OR_INVALID','difference':None}
    delta=float(estimate-reference);z=delta/error
    valid=abs(delta)<=max_abs_bias and abs(z)<=2 and gate_status=='RESOLVED'
    return {'status':'PASS' if valid else 'UNRESOLVED','difference':delta,'z_conditional':float(z),
            'max_abs_bias':float(max_abs_bias),'control_gates':gate_status}


def integrated_autocorrelation(series):
    """Pooled within-chain initial-positive autocorrelation, with length gate."""
    x=np.asarray(series)
    if x.ndim!=2 or x.shape[0]<3 or x.shape[1]<8 or not np.isfinite(x).all():
        return {'status':'UNRESOLVED_INSUFFICIENT_SERIES','tau_int':None}
    y=x.real-x.real.mean(axis=1,keepdims=True);n=x.shape[1]
    var=float(np.mean(y*y))
    if var<=0:return {'status':'UNRESOLVED_ZERO_VARIANCE','tau_int':None}
    tau=.5;window=0
    for lag in range(1,n//2):
        rho=float(np.mean(y[:,:-lag]*y[:,lag:])/var)
        if rho<=0:break
        tau+=rho;window=lag
        if lag>=5*tau:break
    ok=n>=50*tau and window>=5*tau
    return {'status':'CONDITIONAL' if ok else 'UNRESOLVED_SERIES_TOO_SHORT',
            'tau_int':tau,'window':window,'sweeps_per_chain':n,
            'ess_estimate':float(x.shape[0]*n/(2*tau)),
            'scope':'pooled within-chain initial-positive; finite-chain centering can bias low'}


def summarize_validation_run(result,pairs,dt,*,fit_window):
    """Whole-chain ED comparisons, conditional gap fits and descendant GLS."""
    from .analysis import fit_connected,descendant_gls,paired_drift
    blocks=result['blocks'];ids=len(blocks['B1']['weight_numerator']);grid=result['exact_grid'];pairs=tuple(pairs)
    counts=np.asarray([sum(blocks[b]['weight_numerator'][i] for b in ('B1','B2','B3')) for i in range(ids)])
    def chain_mean(key):
        a=sum(blocks[b]['channel_'+key] for b in ('B1','B2','B3'))
        return a/counts.reshape((ids,)+(1,)*(a.ndim-1))
    def summary(samples,reference):
        a=np.asarray(samples);w=counts.reshape((ids,)+(1,)*(a.ndim-1));numerator=np.sum(w*a,axis=0);den=counts.sum()
        mean=numerator/den;loo=(numerator[None,...]-w*a)/(den-counts).reshape((ids,)+(1,)*(a.ndim-1))
        se=np.sqrt((ids-1)/ids*np.sum((loo.real-loo.real.mean(axis=0))**2,axis=0))
        diff=mean.real-np.asarray(reference).real
        z=np.divide(diff,se,out=np.full_like(diff,np.nan,dtype=float),where=se>0)
        return {'value':mean.real,'imaginary':mean.imag,'se':se,'ed':np.asarray(reference).real,'z_conditional':z}
    equal={k:summary(chain_mean(k),result['exact_equal_time'][k]) for k in ('energy','m2','S_L')}
    channels={name:summary(chain_mean(name),ref) for name,ref in grid['channels_raw'].items()}
    corr=result['connected'];reference=grid['singlet_connected']
    singlet={'value':corr['connected'].real,'imaginary':corr['connected'].imag,'se':corr['se'],
             'ed':reference.real,'z_conditional':np.divide(corr['connected'].real-reference.real,corr['se'],
                out=np.full_like(corr['se'],np.nan,dtype=float),where=corr['se']>0)}
    lags=tuple(sorted({j-i for i,j in pairs}));times=np.array(lags)*dt
    fits={};loo_fits={}
    for name in ('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT'):
        if name not in grid['channels_raw']:continue
        c=chain_mean(name).real
        grouped=np.stack([np.mean(c[:,[j-i==lag for i,j in pairs]],axis=1) for lag in lags],axis=1)
        try:
            total=np.sum(grouped*counts[:,None],axis=0);den=counts.sum()
            central=fit_connected(times,total/den,fit_window)
            reps=[fit_connected(times,(total-grouped[i]*counts[i])/(den-counts[i]),fit_window) for i in range(ids)]
            if central.value is None or any(x.value is None for x in reps):raise ValueError('unresolved fitted curve')
            values=np.array([x.value for x in reps]);se=np.sqrt((ids-1)/ids*np.sum((values-values.mean())**2))
            fits[name]={'status':'CONDITIONAL','value':central.value,'se':float(se),'fit':central.diagnostics};loo_fits[name]=values
        except (ValueError,FloatingPointError,np.linalg.LinAlgError):fits[name]={'status':'UNRESOLVED_FIT'}
    required=('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT')
    gls={'status':'UNRESOLVED_CHANNEL_FITS'}
    if all(k in loo_fits for k in required):
        sp=np.array([fits['dphi']['value']-fits['phi_perp']['value'],fits['ddphi']['value']-fits['phi_perp']['value'],
                     fits['dJ']['value']-fits['current_J']['value'],fits['dT']['value']-fits['tensor_T']['value']])
        l=np.array([loo_fits['dphi']-loo_fits['phi_perp'],loo_fits['ddphi']-loo_fits['phi_perp'],
                    loo_fits['dJ']-loo_fits['current_J'],loo_fits['dT']-loo_fits['tensor_T']]).T
        centered=l-l.mean(axis=0);cov=(ids-1)/ids*(centered.T@centered)
        try:
            r=descendant_gls(sp,cov);gls={'status':r.status,'value':r.value,'se':r.error,'diagnostics':r.diagnostics,'spacings':sp,'covariance':cov}
        except (ValueError,np.linalg.LinAlgError):gls={'status':'UNRESOLVED_DESCENDANT_GLS'}
    drift={};block_summaries={}
    for key in ('energy','m2'):
        a=blocks['B2']['channel_'+key].real/blocks['B2']['weight_numerator'];b=blocks['B3']['channel_'+key].real/blocks['B3']['weight_numerator']
        d=paired_drift(a[:,None],b[:,None],np.ones(1))
        drift[key]={'difference':d.value,'se':d.error,'z':d.value/d.error if d.error else None,'weights':[1.0]}
        a1=blocks['B1']['channel_'+key].real/blocks['B1']['weight_numerator']
        d13=paired_drift(a1[:,None],b[:,None],np.ones(1))
        drift[key]['B3_minus_B1']={'difference':d13.value,'se':d13.error,'z':d13.value/d13.error if d13.error else None}
        rows={}
        for block in ('B1','B2','B3'):
            num=blocks[block]['channel_'+key].real;w=blocks[block]['weight_numerator'];den=w.sum();total=num.sum()
            loo=(total-num)/(den-w);se=float(np.sqrt((ids-1)/ids*np.sum((loo-loo.mean())**2)))
            per_chain=num/w
            rows[block]={'value':float(total/den),'se':se,'per_chain_min':float(per_chain.min()),
                         'per_chain_max':float(per_chain.max()),'per_chain_median':float(np.median(per_chain))}
        block_summaries[key]=rows
    weights=result['series']['weight'];ess=float(weights.sum()**2/(weights.size*np.sum(weights**2)))
    autocorr={}
    for k in ('energy','m2'):
        values=result['series'][k].real;mean=float(np.sum(weights*values)/weights.sum())
        autocorr[k]=integrated_autocorrelation(weights*(values-mean))
        autocorr[k]['scope']=autocorr[k].get('scope','insufficient series')+'; weighted influence series for ratio estimate'
    return {'equal':equal,'channels':channels,'singlet':singlet,'fits':fits,'descendant_gls':gls,'drift':drift,'block_summaries':block_summaries,
            'autocorrelation':autocorr,'reweight_ess_fraction':ess,'weight_min':float(weights.min()),
            'weight_max':float(weights.max()),'acceptance':float(result['series']['accept'].mean()),'singlet_diagnostics':result['diagnostics']}


def run_singlet_smoke(*,n,g,dt,slices,chain_ids,root_seed,task_id,pairs,block_length,
                      warmup=0,step=.3,processes=1,output_dir=None,spotcheck=True,all_channels=True,
                      fit_window=None,operator_index=None,training_chain_ids=None,gevp_times=None,
                      sampler='whole_path',bridge_weight=0.,bridge_theta0=.9,bridge_geometry='orbital_rotating',measure_every=1,
                      _precomputed_run=None):
    """Run a small fixed-geometry singlet smoke, saving raw sums when requested.

    This is not the complete production validation pipeline: controls,
    fitted spectra, scalar/tensor channels and integrated gates are absent.
    It never marks a physics comparison as resolved.
    """
    from .parallel import run_singlet_chains
    from .correlators import connected_whole_chain
    from .propagator import Strang2Sym
    from .model import trial_frames
    from .high_precision import decimal_check
    ids=tuple(chain_ids)
    if len(ids)<3:raise ValueError('whole-chain jackknife needs at least 3 chains')
    run=run_singlet_chains(n=n,g=g,dt=dt,slices=slices,chain_ids=ids,root_seed=root_seed,
                           task_id=task_id,pairs=pairs,block_length=block_length,warmup=warmup,
                           step=step,processes=processes,all_channels=all_channels,sampler=sampler,
                           bridge_weight=bridge_weight,bridge_theta0=bridge_theta0,bridge_geometry=bridge_geometry,measure_every=measure_every) if _precomputed_run is None else _precomputed_run
    if tuple(run['chain_ids'])!=ids or len(run['chains'])!=len(ids):raise ValueError('precomputed run chain IDs do not match')
    first=run['chains'][0];pair_indices=first['pair_indices'];blocks={}
    for block in ('B1','B2','B3'):
        blocks[block]={key:np.concatenate([c['blocks'][block][key] for c in run['chains']],axis=0)
                       for key in ('weight_numerator','one_numerator','late_one_numerator','two_numerator','count')}
        if all_channels:
            for key in first['channel_raw_sums'][block]:
                blocks[block]['channel_'+key]=np.concatenate([c['channel_raw_sums'][block][key] for c in run['chains']],axis=0)
    raw={key:sum(blocks[block][key] for block in ('B1','B2','B3')) for key in blocks['B1']}
    connected=connected_whole_chain(raw['two_numerator'],raw['one_numerator'],raw['weight_numerator'],pair_indices,
                                    late_one_numerator=raw['late_one_numerator'],deterministic_weights=(bridge_weight==0))
    diagnostics=singlet_diagnostics(blocks,ids,pairs,dt,fit_window=fit_window,operator_index=operator_index,
                                    training_chain_ids=training_chain_ids,gevp_times=gevp_times,deterministic_weights=(bridge_weight==0))
    refgrid=exact_reference_grid(n,g,dt*slices,[(i*dt,j*dt) for i,j in pairs])
    exact={'status':refgrid['status'],'N':n,'g':g,'theta':dt*slices,'relative':refgrid['relative'],
           'anchors':[{'t1':i*dt,'t2':j*dt,'connected':refgrid['singlet_connected'][k],
                       'early_one_point':refgrid['singlet_early'][k],'late_one_point':refgrid['singlet_late'][k]}
                      for k,(i,j) in enumerate(pairs)]}
    equal_reference=exact_equal_time(n,g,dt*slices,lmax=min(2,n-1)) if all_channels else None
    checks={'status':'UNRESOLVED_NOT_RUN'}
    if spotcheck:
        p=Strang2Sym(n,g,dt);selected=[]
        for criterion in ('max_condition','max_cut_logdet_spread'):
            chain=max(run['chains'],key=lambda c:c['worst_paths'][criterion]['score'])
            info=chain['worst_paths'][criterion];fields=info['fields']
            layers=np.stack([p.layer(fields[None,i,:])[0] for i in range(slices)])
            representative=max(pairs,key=lambda pair:pair[1]-pair[0])
            checked=decimal_check(layers,trial_frames(n)[0],representative[0],representative[1])
            selected.append({'criterion':criterion,'chain_id':chain['chain_id'],'sweep':info['sweep'],
                             'score':info['score'],'pair':representative,'result':checked})
        checks={'status':'EMPIRICALLY_VERIFIED_HIGH_PREC' if all(x['result']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC' for x in selected) else 'UNRESOLVED_HIGH_PREC',
                'checked':selected,'scope':'worst measured-sweep paths by condition/logdet; warmup and other endpoints not certified'}
    if output_dir is not None:
        out=Path(output_dir);out.mkdir(parents=True,exist_ok=True)
        arrays={f'{block}_{key}':value for block,items in blocks.items() for key,value in items.items()}
        arrays['chain_ids']=np.asarray(ids);arrays['final_fields']=np.stack([c['final_fields'] for c in run['chains']])
        for key in ('energy','m2','accept','weight'):
            arrays['series_'+key]=np.stack([c['series'][key] for c in run['chains']])
        for criterion in ('max_condition','max_cut_logdet_spread'):
            arrays['worst_'+criterion+'_fields']=np.stack([c['worst_paths'][criterion]['fields'] for c in run['chains']])
            arrays['worst_'+criterion+'_scores']=np.array([c['worst_paths'][criterion]['score'] for c in run['chains']])
            arrays['worst_'+criterion+'_sweeps']=np.array([c['worst_paths'][criterion]['sweep'] for c in run['chains']])
        np.savez_compressed(out/'raw_blocks.npz',**arrays)
        metadata={'N':n,'g':g,'dt':dt,'theta':dt*slices,'slices':slices,'chain_ids':ids,
                  'pairs':pairs,'unique_times':first['unique_times'],'pair_indices':pair_indices,
                  'block_length':block_length,'root_seed':root_seed,'task_id':task_id,
                  'status':'UNRESOLVED_MISSING_FULL_CONTROLS','spotcheck_status':checks['status'],
                  'all_channels':all_channels,'spectroscopy_components':'equal M average and one spin direction',
                  'sampler':sampler,'bridge_weight':bridge_weight,'bridge_theta0':bridge_theta0,'bridge_geometry':bridge_geometry,
                  'measure_every':measure_every}
        (out/'run_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n',encoding='utf8')
    return {'status':'UNRESOLVED_MISSING_FULL_CONTROLS','blocks':blocks,'connected':connected,
            'diagnostics':diagnostics,'exact':exact,'exact_equal_time':equal_reference,'high_precision':checks,
            'exact_grid':refgrid,'series':{key:np.stack([c['series'][key] for c in run['chains']]) for key in ('energy','m2','accept','weight')},
            'raw_file':str(Path(output_dir)/'raw_blocks.npz') if output_dir else None,
            'missing':['dt_control','theta_control','plateau_gate','descendant_gls','angular_component_averaging']}
