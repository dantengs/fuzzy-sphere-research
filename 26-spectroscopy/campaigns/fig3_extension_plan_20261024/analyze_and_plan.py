"""Use only matched-g large-N data and enumerate the missing original-like grid.
No eigensolver, SSH, or Slurm submission is invoked.
"""
from pathlib import Path
from decimal import Decimal
from collections import Counter,defaultdict
import csv,json,struct,hashlib,sys,tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import scienceplots

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'fig3_redraw_20261024'/'validation'/'validated_points.csv'
PRODUCER=ROOT.parent/'fig3_m2_submit_20261023'

def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),quoting=csv.QUOTE_ALL);w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def key(n,g):return int(n),float(g).hex()

def fit(data,g,ns,obs,label):
    rs=sorted([r for r in data if r['g']==g and r['N'] in ns],key=lambda r:r['N'])
    assert [r['N'] for r in rs]==ns
    x=np.log([r['N'] for r in rs]);y=np.log([r[obs] for r in rs]);xc=x-x.mean()
    slope=float(xc@(y-y.mean())/(xc@xc));intercept=float(y.mean()-slope*x.mean())
    residual=y-(intercept+slope*x)
    return {'g':g,'observable':obs,'window':label,'Ns':';'.join(map(str,ns)),'Nmin':min(ns),'Nmax':max(ns),
            'n_points':len(ns),'residual_df':len(ns)-2,'Delta_effective':(-1 if obs=='m2_component' else -2)*slope,
            'rms_log_residual':float(np.sqrt(np.mean(residual**2))),
            'interpretation':'finite-window effective slope; no statistical confidence interval or continuum acceptance'}

def grid_row(n,g,phase,existing):
    exists=key(n,g) in existing
    return {'point_id':f'N{n}_g{struct.pack(">d",g).hex()}','N':n,'g':g,'g_decimal':format(Decimal(str(g)),'f'),
            'g_hex':g.hex(),'g_bits':format(struct.unpack('>Q',struct.pack('>d',g))[0],'064b'),
            'phase':phase,'already_measured':exists,
            'required_action':'reuse verified existing measurement' if exists else
                              'special H/C2/P degeneracy resolution before g=0 measurement' if g==0 else
                              'measure m2 and A_phi at this exact common coupling',
            'observables':'m2_component,A_phi,Q_amp_raw,m_expect,SO5sum convention',
            'target_states':'L0 ground C2=0 and phi C2=2 P-',
            'reuse_inputs':'g-independent s0 basis/operators; fresh root norm/PH/nativeGamma checks',
            'new_current_or_stress_required':False,'submitted':False}

def main():
    data=[{'N':int(r['N']),'g':float(r['g']),'m2_component':float(r['m2_component']),'A_phi':float(r['A_phi'])} for r in read(SOURCE)]
    existing={key(r['N'],r['g']) for r in data};assert len(existing)==40
    fits=[]
    for lo in [5,6,7,8]:
        for add11 in [False,True]:
            ns=list(range(lo,10))+([11] if add11 else [])
            if len(ns)<3:continue
            for obs in ['m2_component','A_phi']:fits.append(fit(data,.9,ns,obs,'Nmin-9+11' if add11 else 'Nmin-9'))
    pairfits=[]
    for g,ns in [(.9437,[10,11]),(.9753477137817606,[11,12])]:
        for obs in ['m2_component','A_phi']:pairfits.append(fit(data,g,ns,obs,'two-size diagnostic, different g groups'))
    write(ROOT/'LARGE_N_FSS_COMPARISON.csv',fits);write(ROOT/'LARGE_N_TWO_SIZE_DIAGNOSTICS.csv',pairfits)
    stability=[]
    for obs in ['m2_component','A_phi']:
        before=[r['Delta_effective'] for r in fits if r['observable']==obs and r['window']=='Nmin-9' and r['Nmin']<=7]
        after=[r['Delta_effective'] for r in fits if r['observable']==obs and r['window']=='Nmin-9+11' and r['Nmin']<=7]
        stability.append({'observable':obs,'compared_Nmin':'5;6;7','window_span_without_N11':max(before)-min(before),
                          'window_span_with_N11':max(after)-min(after),'improved_by_this_spread_metric':max(after)-min(after)<max(before)-min(before)})
    write(ROOT/'WINDOW_STABILITY_SUMMARY.csv',stability)

    priority=[float(Decimal(s)) for s in ['0.885','0.895','0.900','0.905']]
    wide=[float(Decimal(i)/Decimal(10)) for i in range(21)]
    assert wide[9]==.9 and wide[-1]==2.
    p1=[grid_row(n,g,'P1_fill_common_grid',existing) for n in range(5,13) for g in priority]
    p1missing=[r for r in p1 if not r['already_measured']]
    assert len(p1missing)==11
    p1keys={key(r['N'],r['g']) for r in p1missing}
    p2=[]
    for n in range(5,13):
        for g in wide:
            phase='P3_special_g_zero' if g==0 else 'P1_fill_common_grid' if key(n,g) in p1keys else 'P2_wide_positive_grid'
            p2.append(grid_row(n,g,phase,existing))
    regular=[r for r in p2 if not r['already_measured'] and r['phase']=='P2_wide_positive_grid']
    zero=[r for r in p2 if r['g']==0]
    allgrid={key(r['N'],r['g']):r for r in p1+p2}
    assert len(allgrid)==192 and len(regular)==152 and len(zero)==8
    assert sum(not r['already_measured'] for r in allgrid.values())==171
    write(ROOT/'P1_COMMON_GRID_ALL_32.csv',p1);write(ROOT/'P1_MISSING_11.csv',p1missing)
    write(ROOT/'WIDE_GRID_ALL_168.csv',p2);write(ROOT/'P2_MISSING_POSITIVE_152.csv',regular)
    write(ROOT/'P3_G_ZERO_SPECIAL_8.csv',zero)
    write(ROOT/'ALL_TARGETS_UNION_192.csv',list(allgrid.values()))
    observed=[]
    for n in range(5,13):
        pp=(PRODUCER/('results_5355' if n<=9 else 'results_5363_5365')/f'N{n}')
        raw=read(pp/'results.csv');run=tomllib.loads((pp/'run.toml').read_text(encoding='utf-8'))
        obs={'N':n,'observed_points':len(raw),'observed_g_min':min(float(r['g']) for r in raw),'observed_g_max':max(float(r['g']) for r in raw),
             'observed_setup_s':float(run['setup_wall_s']),
             'observed_mean_solve_measure_s':float(np.mean([float(r['wall_solve_s'])+float(r['wall_measure_s']) for r in raw])),
             'observed_peak_rss_GiB':max(float(r['maxrss_gib']) for r in raw)}
        observed.append(obs)
    write(ROOT/'ACTUAL_MEASURED_RESOURCE_BASELINES.csv',observed)
    resources=[]
    recommendations={10:(16,32,1,3),11:(64,96,2,6),12:(128,200,4,16)}
    for n in [10,11,12]:
        base=next(r for r in observed if r['N']==n);cpu,mem,p1wall,p2wall=recommendations[n]
        for phase,points,wall in [('P1', [r for r in p1missing if r['N']==n],p1wall),
                                  ('P2',[r for r in regular if r['N']==n],p2wall)]:
            resources.append({'phase':phase,'N_group':str(n),'new_unique_points':len(points),'CPUs':cpu,'mem_GiB':mem,
                              'walltime_request_hours':wall,'baseline_seconds_at_observed_local_cost':base['observed_setup_s']+len(points)*base['observed_mean_solve_measure_s'],
                              'status':'advisory allocation, not measured broad-g runtime','condition':'benchmark low/mid/high g; preserve passing pilot points; batch compatible basis; no submit'})
    resources.append({'phase':'P2','N_group':'5;6;7;8;9','new_unique_points':sum(r['N']<=9 for r in regular),
                      'CPUs':16,'mem_GiB':32,'walltime_request_hours':2,'baseline_seconds_at_observed_local_cost':'not extrapolated across all g',
                      'status':'reuse proven low-N batch allocation; broad-g convergence not measured',
                      'condition':'sequential N/g, preserve matching s0 metadata and operator; no submit'})
    write(ROOT/'RESOURCE_PLAN.csv',resources)
    plan={'submitted':False,'why_previous_run_was_narrow':'5355 common4gN5-9;5363-5365 oldtuningpointsets instead ofsamecommon grid',
          'phase1':{'target_cells':32,'existing':21,'missing':11,'missing_by_N':dict(Counter(r['N'] for r in p1missing))},
          'wide_grid':{'g_min':0,'g_max':2,'step':.1,'N':list(range(5,13)),'target_cells':168,'existing':6,'missing':162,
                       'new_positive_points_before_phase1':154,'zero_special':8},
          'union_with_local4g':{'target_cells':192,'existing':21,'new_positive':163,'new_g0_special':8,'new_total':171},
          'phase2_after_P1':{'additional_positive':152,'new_zero_special_separate':8},
          'same_g_no_interpolation_for_current_stability':True,
          'g0_policy':'Current H-only Lanczos + post_c expectations may return mixed C2 in degenerate windows. Resolve H/C2/P jointly and define g->0+ continuation for remaining multiplicity before using zero point.',
          'source_sha256':sha(SOURCE),'resources':'RESOURCE_PLAN.csv','baseline':'ACTUAL_MEASURED_RESOURCE_BASELINES.csv'}
    (ROOT/'EXPANSION_PLAN.json').write_text(json.dumps(plan,ensure_ascii=False,indent=2),encoding='utf-8')

    plt.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral'],'mathtext.fontset':'stix','font.size':8,
                         'axes.labelsize':9,'axes.titlesize':8.5,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
                         'pdf.fonttype':42,'svg.fonttype':'none','savefig.bbox':None})
    with plt.style.context(['science','no-latex']):
        matplotlib.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral'],'mathtext.fontset':'stix','savefig.bbox':None,
                                    'pdf.fonttype':42,'svg.fonttype':'none','font.size':8})
        fig,axes=plt.subplots(1,3,figsize=(178/25.4,78/25.4))
        fig.subplots_adjust(left=.078,right=.992,bottom=.27,top=.86,wspace=.40)
        for ax,obs,title in zip(axes[:2],['m2_component','A_phi'],[r'(a) From $\langle m_i^2\rangle$',r'(b) From $A_\phi$']):
            for label,col,mk,ls in [('Nmin-9','#3C5488','o','-'),('Nmin-9+11','#7853A5','s','--')]:
                rs=[r for r in fits if r['observable']==obs and r['window']==label and r['Nmin']<=7]
                display=r'$N_{\min}$–$9$' if label=='Nmin-9' else r'$N_{\min}$–$9$ + $11$'
                ax.plot([r['Nmin'] for r in rs],[r['Delta_effective'] for r in rs],color=col,marker=mk,ls=ls,lw=.9,ms=3.5,label=display)
            last=next(r for r in fits if r['observable']==obs and r['Nmin']==8)
            ax.plot(8,last['Delta_effective'],ls='none',marker='s',mfc='white',mec='#7853A5',ms=4)
            ax.set_xticks([5,6,7,8]);ax.set_xlabel(r'$N_{\min}$');ax.set_ylabel(r'$\Delta_\phi^{\rm eff}$');ax.set_title(title)
        axes[0].legend(loc='upper right',fontsize=6.8)
        ax=axes[2]
        for obs,col,mk,label in [('m2_component','#3C5488','o',r'$m^2$'),('A_phi','#D3834B','^',r'$A_\phi$')]:
            rs=[r for r in pairfits if r['observable']==obs]
            ax.plot([0,1],[r['Delta_effective'] for r in rs],ls='none',color=col,marker=mk,ms=4,label=label)
        ax.set_xticks([0,1],['N10–11\n$g=.9437$','N11–12\n$g=.97535$']);ax.set_xlim(-.4,1.4)
        ax.set_ylim(.563,.594);ax.set_ylabel(r'$\Delta_\phi^{\rm pair}$');ax.set_title('(c) Two-size diagnostics');ax.legend(loc='upper right',fontsize=6.8)
        fig.text(.078,.055,'(a,b): fixed g=0.900; open square uses N8,9,11 (df=1). (c): different g, df=0; no stability claim.',fontsize=6.7)
        sys.path.insert(0,str(Path.home()/'.codex'/'skills'/'scientific-visualization'/'scripts'))
        from figure_export import export_figure
        export_figure(fig,ROOT/'LargeN_FSS_comparison',formats=['pdf','svg','png'],dpi=400,bbox_inches=None,overwrite=True,write_manifest=True,
                      provenance={'source_sha256':sha(SOURCE),'fixed_g':.9,'pair_groups_not_combined':True,'new_eigensolves':0,'new_jobs':0})
        plt.close(fig)
    print(json.dumps({'stability':stability,'plan':plan},ensure_ascii=False,indent=2))

if __name__=='__main__':main()
