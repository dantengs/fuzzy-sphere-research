"""Standalone saved-window diagnostics. No new family/P/D classification."""
from pathlib import Path
import hashlib
import json
import shutil
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap, BoundaryNorm

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
HANDOFF=ROOT/'new_windows_handoff_20261030'
INPUTS=OUT/'source_inputs';INPUTS.mkdir(exist_ok=True)
FULL='finite_saved_window_complete_K_action'
SETTINGS=['S0','T2','W1','W2']
ALL_SETTINGS=['S0','S1','S2','T2','W1','W2']
COLORS={'S0':'#4B5563','S1':'#729AB2','S2':'#395A7F','T2':'#25887D','W1':'#B58541','W2':'#713F63'}
MARKERS={'S0':'o','S1':'v','S2':'s','T2':'P','W1':'^','W2':'D'}
hashes={};exports=[]


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def read(name):
    frozen=INPUTS/name
    if not frozen.exists():shutil.copy2(HANDOFF/name,frozen)
    hashes['source_inputs/'+name]=sha(frozen)
    return pd.read_csv(frozen,encoding='utf-8-sig')


K=read('N10_three_sector_energy_diagnostics.csv')
T=read('t_L2_N5_N10_window_diagnostics.csv')
S=read('run_summary.csv')
D=read('N10_source_target_design.csv')
C=read('fig4_candidates_summary.csv')
assert len(K)==12 and len(T)==58 and len(S)==29
assert set(T[T.N==9].setting)=={'S0','S1','S2','W1','W2'}
assert set(T[T.N==10].setting)==set(SETTINGS)
assert K[['sigma_Delta','dominant_raw_weight','new_final_class']].isna().all().all()
assert T[['new_parent_weight','sigma_Delta']].isna().all().all()

paper=ROOT/'manuscript_merge_20261030'
protected=list((paper/'project').rglob('*.tex'))
protected += [p for p in [paper/'project/fs_families_latest.pdf',paper/'project/fs_validation_summary.pdf'] if p.exists()]
before={str(p):sha(p) for p in protected}

# Independently rebind the plotted CSV rows to their raw production CSV records.
checks=[]
if '--plot-only' not in sys.argv:
    for (n,setting),group in T.groupby(['N','setting']):
        run=(ROOT/'N10_windows_20261030/results' if n==10 else ROOT/'N_lt9_20261029/results')/f'N{n}_{setting}'
        p=run/'kk/projected_states.csv';proj=pd.read_csv(p)
        hashes[str(p.relative_to(ROOT)).replace('\\','/')]=sha(p)
        specpath=run/'spectrum.tsv';spec=pd.read_csv(specpath,sep='\t')
        hashes[str(specpath.relative_to(ROOT)).replace('\\','/')]=sha(specpath)
        for row in group.itertuples():
            hit=proj[(proj.pair==row.pair)&(proj.L==2)&(proj.C2==5)&np.isclose(proj.threshold,.25)].sort_values('energy')
            assert len(hit)>0
            x=hit.iloc[0]
            assert abs(x.delta-row.projected_Delta)<1e-13
            assert abs(x.K2-row.K2)<1e-13 and x.status==row.channel_status
            # The handoff's calibrated raw energies are cross-checked using the
            # same manifest alpha and the raw vacuum in the current spectrum.
            summary=S[(S.N==n)&(S.setting==setting)].iloc[0]
            a,b=[int(v) for v in row.pair.replace('s','').split('_')]
            raw=spec[(spec.sA==a)&(spec.sB==b)&(spec.L==2)&(abs(spec.C2-5)<1e-5)].sort_values('energy').head(2)
            delta=summary.alpha*(raw.energy.to_numpy()-spec.energy.min())
            assert len(delta)==2 and max(abs(delta-np.array([row.raw_Delta_low,row.raw_Delta_high])))<1e-12
            checks.append(dict(run=row.run,pair=row.pair,plotted_projection_and_raw_doublet_match=True))
        if n==10:
            covpath=run/'kk/channel_coverage.csv';cov=pd.read_csv(covpath)
            hashes[str(covpath.relative_to(ROOT)).replace('\\','/')]=sha(covpath)
            for row in K[K.setting==setting].itertuples():
                hit=proj[(proj.pair==row.pair)&(proj.L==row.L)&(proj.C2==row.C2)&np.isclose(proj.threshold,.25)&(proj['mode']==row.source_mode_number)]
                assert len(hit)==1
                x=hit.iloc[0]
                assert abs(x.delta-row.Delta_bar)<1e-13 and abs(x.K2-row.K2)<1e-13
                assert x.status==row.channel_status
                a,b=[int(v) for v in row.pair.replace('s','').split('_')]
                hit=cov[(cov.sA==a)&(cov.sB==b)&(cov.L==row.L)&(cov.C2==row.C2)&np.isclose(cov.threshold,.25)]
                assert len(hit)==1
                def count(s):return 0 if pd.isna(s) else len(str(s).split(';'))
                assert count(hit.iloc[0].source_ids)==row.admitted_source_count
                assert count(hit.iloc[0].excluded_ids)==row.excluded_source_count
                checks.append(dict(run=row.run,candidate=row.candidate,projection_and_source_counts_match=True))

# Match production energies to a baseline at the SAME production threshold.
# A historical energy-neighborhood anchor may come from a different subspace.
baseline_file=INPUTS/'N10_old_projection_baseline.json'
if not baseline_file.exists():
    oldpath=Path('E:/CodeXFiles/fuzzy sphere计算事务/N12_mainchain_blind_20261028/inputs/kk/N10/meta.json')
    oldmeta=json.loads(oldpath.read_text(encoding='utf8'))
    wanted={('s1_s1_L2',9),('s0_s0_L2',14),('s1_s1_L1',5)}
    subset=dict(source_meta_sha256=sha(oldpath),exporter=oldmeta['exporter'],calibration=oldmeta['calibration'],
        production_projections=[p for p in oldmeta['production_projections'] if (p['block'],round(p['C2'])) in wanted])
    baseline_file.write_text(json.dumps(subset,indent=2),encoding='utf8')
oldmeta=json.loads(baseline_file.read_text(encoding='utf8'));hashes['source_inputs/'+baseline_file.name]=sha(baseline_file)
baseline_rows=[]
for row in K[K.setting=='S0'].itertuples():
    pro=[p for p in oldmeta['production_projections'] if p['block']==f'{row.pair}_L{row.L}' and abs(p['C2']-row.C2)<1e-5]
    p25=next(p for p in pro if abs(p['threshold']-.25)<1e-12)
    d25=oldmeta['calibration']['alpha']*(np.asarray(p25['energies'])-oldmeta['calibration']['E0'])
    closest=float(d25[np.argmin(abs(d25-row.Delta_bar))])
    err=float(row.Delta_bar-closest);assert abs(err)<1e-12
    anchors=[]
    for p in pro:
        ds=oldmeta['calibration']['alpha']*(np.asarray(p['energies'])-oldmeta['calibration']['E0'])
        if len(ds) and min(abs(ds-row.anchor_old_Delta))<1e-12:anchors.append(float(p['threshold']))
    baseline_rows.append(dict(candidate=row.candidate,old_production_threshold=.25,
        old_production_Delta=closest,new_S0_Delta=row.Delta_bar,Delta_difference=err,
        energy_regression_pass=True,old_admitted_count=len(p25['source_ids']),new_S0_admitted_count=row.admitted_source_count,
        historical_neighborhood_anchor=row.anchor_old_Delta,
        old_production_thresholds_reproducing_anchor=';'.join(map(str,anchors)),
        family_weight_regression_performed=False,microscopic_identity_certified=False))
pd.DataFrame(baseline_rows).to_csv(OUT/'N10_same_threshold_baseline_regression.csv',index=False)

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
    'font.size':7,'axes.labelsize':7,'axes.titlesize':8,'xtick.labelsize':6.5,'ytick.labelsize':6.5,
    'legend.fontsize':6.3,'legend.frameon':False,'axes.spines.right':False,'axes.spines.top':False,
    'axes.linewidth':.65,'pdf.fonttype':42,'svg.fonttype':'none'})


def panel(ax,label):
    ax.text(-.17,1.035,label,transform=ax.transAxes,fontweight='bold',fontsize=9,va='bottom')


def save(fig,name):
    fig.canvas.draw()
    for ext in ['pdf','svg']:fig.savefig(OUT/f'{name}.{ext}',bbox_inches='tight')
    fig.savefig(OUT/f'{name}.png',dpi=350,bbox_inches='tight')
    fig.savefig(OUT/f'{name}.tiff',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})
    exports.append(dict(name=name,width_mm=fig.get_figwidth()*25.4,height_mm=fig.get_figheight()*25.4))
    plt.close(fig)


targets=[('rep30_L2',30,2,1e-8,1e-8),('rep55_L2',55,2,1e-6,1e-7),('rep14_L1',14,1,1e-5,1e-3)]
fig,axes=plt.subplots(3,3,figsize=(7.205,6.25),layout='constrained',sharex='col')
fig.set_constrained_layout_pads(w_pad=.07,h_pad=.07,hspace=.07,wspace=.09)
for j,(key,rep,L,dscale,kscale) in enumerate(targets):
    group=K[K.candidate==key].set_index('setting').loc[SETTINGS]
    for i,column,scale in [(0,'Delta_shift_from_new_S0',dscale),(1,'K2',kscale)]:
        ax=axes[i,j];values=group[column].to_numpy()/scale
        ax.axhline(0,c='.75',lw=.65,zorder=1)
        ax.plot(range(4),values,c='.75',lw=.7,zorder=2)
        for x,(tag,y) in enumerate(zip(SETTINGS,values)):
            ax.plot(x,y,marker=MARKERS[tag],c=COLORS[tag],ms=4,ls='none',zorder=3)
        ax.set_xlim(-.35,3.35)
        exponent=int(round(np.log10(scale)))
        ylabel=(r'$\delta\langle\Delta\rangle$' if i==0 else r'$\langle K^2\rangle$')+rf' ($\times10^{{{exponent}}}$)'
        ax.set_ylabel(ylabel)
        ax.set_xticks(range(4),SETTINGS)
        panel(ax,chr(97+3*i+j))
        if i==0:
            ax.set_title(r'SO(5) Rep. $\mathbf{'+str(rep)+r'}$, $\ell='+str(L)+'$',pad=9)
            ax.text(.02,.96,r'$\langle\Delta\rangle_{\rm S0}=$'+f'{group.iloc[0].Delta_bar:.6f}',
                    transform=ax.transAxes,va='top',fontsize=6,color='.25')
            # Keep the numerical annotation away from the plotted points.
            lo,hi=ax.get_ylim();ax.set_ylim(lo,hi+(hi-lo)*.25)
    ax=axes[2,j]
    inc=group.admitted_source_count.to_numpy();exc=group.excluded_source_count.to_numpy()
    ax.bar(range(4),inc,width=.57,color='#6A8FAA',label='Admitted')
    ax.bar(range(4),exc,bottom=inc,width=.57,color='#E3D5C3',hatch='///',edgecolor='#8C7B65',lw=.4,label='Excluded')
    for x,(a,b) in enumerate(zip(inc,exc)):
        ax.text(x,a+b+.025*max(inc+exc),f'{a}+{b}',ha='center',va='bottom',fontsize=6)
    ax.set_ylim(0,max(inc+exc)*1.25)
    labels=[tag+'\n'+('Full' if group.loc[tag].channel_status==FULL else 'Partial') for tag in SETTINGS]
    ax.set_xticks(range(4),labels);ax.set_ylabel('Source records');panel(ax,chr(103+j))
    if j==0:ax.legend(loc='upper left',fontsize=6,handlelength=1.2)
fig.suptitle(r'$N=10$, $g=0.9437$: three saved-projection energy neighborhoods',fontsize=9)
fig.supxlabel('Nominal source budget: 60/60/90/120; target cap: 6.2/8.2/7.2/8.2 (S0/T2/W1/W2).\nThreshold = 0.25. Full/Partial are channel flags; actual source sets vary.\nLines guide settings; energy matches do not certify microscopic mode identity.',fontsize=6.4)
save(fig,'Figure_A_N10_three_channels')

# Compact numerical table: all displayed values retain their source precision in CSV.
table_rows=[]
for key,rep,L,_,_ in targets:
    for row in K[K.candidate==key].set_index('setting').loc[SETTINGS].reset_index().itertuples():
        table_rows.append([str(rep),str(L),row.setting,f'{row.Delta_bar:.9f}',f'{row.K2:.3e}',
                           str(row.admitted_source_count),str(row.excluded_source_count),
                           'Full' if row.channel_status==FULL else 'Partial'])
fig,ax=plt.subplots(figsize=(7.205,3.65));ax.axis('off')
fig.subplots_adjust(left=.02,right=.98,bottom=.03,top=.97)
ax.text(.5,.97,r'$N=10$ saved-projection diagnostics, $g=0.9437$',ha='center',va='top',fontsize=9)
table=ax.table(cellText=table_rows,colLabels=['SO(5) Rep.',r'$\ell$','Window',r'$\langle\Delta\rangle$',r'$\langle K^2\rangle$','Admitted','Excluded','Coverage'],
               cellLoc='center',colLoc='center',bbox=[.015,.18,.97,.69],colWidths=[.12,.05,.10,.20,.15,.12,.12,.14])
table.auto_set_font_size(False);table.set_fontsize(7)
for (row,col),cell in table.get_celld().items():
    cell.set_linewidth(.35);cell.set_edgecolor('.75')
    if row==0:cell.set_facecolor('#E7EDF1');cell.set_text_props(fontweight='bold')
    elif (row-1)//4%2:cell.set_facecolor('#F4F6F7')
    if col==0:cell.set_text_props(fontweight='bold',color='black')
ax.text(.5,.11,'Threshold = 0.25. Counts refer to source columns in the stated subgroup channel.',ha='center',fontsize=6.5)
ax.text(.5,.065,'Numerical digits support window comparisons; they do not specify physical or statistical uncertainties.',ha='center',fontsize=6.5)
ax.text(.5,.02,'SO(5) channels: 30 and 14 in (1,1); 55 in (0,0). No new raw-primary or family classification.',ha='center',fontsize=6.5)
save(fig,'Table_A_N10_window_diagnostics')
K.to_csv(OUT/'N10_window_diagnostics_full_precision.csv',index=False)
D.to_csv(OUT/'N10_source_target_design.csv',index=False)

# Completed t diagnostic, using W2 in all six sizes.
fig,axes=plt.subplots(2,2,figsize=(7.205,5.45),layout='constrained')
fig.set_constrained_layout_pads(w_pad=.07,h_pad=.07,wspace=.08,hspace=.07)
best=T[(T.setting=='W2')&(T.pair=='s1_s1')].sort_values('N');assert len(best)==6
ax=axes[0,0]
for col,color,marker,label in [('raw_Delta_low','#777777','o','Raw lower level'),('raw_Delta_high','#343434','s','Raw upper level'),
                               ('projected_Delta','#B58541','D',r'Projected $\langle\Delta\rangle$')]:
    ax.plot(best.N,best[col],marker+'-',c=color,lw=.8,ms=3,label=label)
ax.plot(best.N,best.reference_t_plus2,'--',c='#395A7F',lw=.9,label=r'$\Delta_t+2$ reference')
ax.set(xlabel='$N$',ylabel=r'$\Delta$ or $\langle\Delta\rangle$',xticks=range(5,11),ylim=(3.19,3.50))
ax.legend(loc='lower right',fontsize=6.2,handlelength=1.5)
ax.set_title(r'$t$, $\ell=2$: raw doublet and projected mode',loc='left');panel(ax,'a')
ax=axes[0,1]
for setting in ['S1','S2','T2','W1','W2']:
    group=T[T.setting==setting].groupby('N').projected_shift_from_S0.agg(lambda x:max(abs(x)))
    ax.plot(group.index,group.values,ls='-' if len(group)>1 else 'none',marker=MARKERS[setting],c=COLORS[setting],ms=3,lw=.8,label=setting)
ax.set_yscale('log');ax.set(xlabel='$N$',ylabel=r'Max. $|\delta\langle\Delta\rangle|$ from S0',xticks=range(5,11),ylim=(1e-16,2e-8))
ax.set_title('Changes within each size and subgroup copy',loc='left');panel(ax,'b')
ax.legend(loc='lower left',ncols=3,columnspacing=.9,handlelength=1.4)
ax=axes[1,0]
for pair,color,marker in [('s0_s0','#395A7F','o'),('s1_s1','#B58541','s')]:
    group=T[(T.setting=='W2')&(T.pair==pair)].sort_values('N')
    ax.plot(group.N,group.K2/1e-9,marker+'-',c=color,lw=.8,ms=3,label='(0,0)' if pair=='s0_s0' else '(1,1)')
ax.set(xlabel='$N$',ylabel=r'$\langle K^2\rangle$ ($\times10^{-9}$)',xticks=range(5,11),ylim=(0,3.8))
ax.set_title('W2 lowering norms in two subgroup copies',loc='left');panel(ax,'c');ax.legend(loc='upper right')
ax=axes[1,1];grid=np.full((12,6),np.nan);labels=[]
for n in range(5,11):
    for pi,pair in enumerate(['s0_s0','s1_s1']):
        labels.append(f'N{n} ({pi},{pi})')
        for si,setting in enumerate(ALL_SETTINGS):
            group=T[(T.N==n)&(T.pair==pair)&(T.setting==setting)]
            if len(group):grid[(n-5)*2+pi,si]=int(group.iloc[0].channel_status==FULL)
cmap=ListedColormap(['#E8CBA5','#5E839F']);cmap.set_bad('#EEEEEE')
ax.pcolormesh(np.arange(7)-.5,np.arange(13)-.5,np.ma.masked_invalid(grid),cmap=cmap,norm=BoundaryNorm([-.5,.5,1.5],2))
ax.set_xlim(-.5,5.5);ax.set_ylim(11.5,-.5)
for j in range(12):
    for i in range(6):
        value=grid[j,i];text='—' if np.isnan(value) else ('Full' if value else 'Part.')
        ax.text(i,j,text,ha='center',va='center',fontsize=5.5,color='white' if value==1 else '#333333')
for y in [1.5,3.5,5.5,7.5,9.5]:ax.axhline(y,c='white',lw=1)
ax.set(xticks=range(6),xticklabels=ALL_SETTINGS,yticks=range(12),yticklabels=labels);ax.tick_params(length=0)
ax.set_title('Channel coverage; N9 W1/W2 now included',loc='left');panel(ax,'d')
fig.suptitle(r'$t$, $\ell=2$: expanded-window diagnostics for $N=5$–10',fontsize=9)
fig.supxlabel(r'Each $N$ uses $g_*(N)$; panel a shows W2, (1,1). Production threshold = 0.25.'+'\nRaw curves follow energy order; they do not certify cross-size operator identity.\n—: setting not in the design. Coverage and small K² do not certify family identity.',fontsize=6.4)
save(fig,'Figure_B_t_doublet_N5_N10')
T.to_csv(OUT/'t_doublet_N5_N10_full_precision.csv',index=False)

# Input availability for every existing Figure 4 cross, with no inferred weights.
catalogue_file=INPUTS/'Figure4_catalogue.csv'
if not catalogue_file.exists():shutil.copy2(paper/'data/Fig04_source.csv',catalogue_file)
old=pd.read_csv(catalogue_file)
hashes['source_inputs/'+catalogue_file.name]=sha(catalogue_file)
cross=old[(old.level>0)&(old.parent_weight<.9)];assert len(cross)==26
available=[]
for row in cross.itertuples():
    h=C[C.raw_id==row.raw_id]
    support=bool(len(h) and h.iloc[0].source_spectrum_supported)
    reason=('new raw source spectra present; family/parity/gauge pending' if support else
            'not in the seven N10 source blocks; target/family paths pending' if row.N==10 else
            'no new N11 window in this batch')
    available.append(dict(raw_id=row.raw_id,family=row.family,N=row.N,L=row.L,level=row.level,historical_P=row.P,
        old_Delta=row.Delta,old_parent_weight=row.parent_weight,new_source_support=support,
        matched_runs=h.iloc[0].matched_runs if len(h) and pd.notna(h.iloc[0].matched_runs) else '',
        new_physical_parity_certified=False,new_parent_weight=np.nan,new_final_class='',status=reason))
availability=pd.DataFrame(available);availability.to_csv(OUT/'Figure4_all_26_crosses_input_availability.csv',index=False)
assert len(availability.query('N<=9 and new_source_support'))==17
assert len(availability.query('N==10 and new_source_support'))==2
assert len(availability.query('N==10 and not new_source_support'))==3
assert len(availability.query('N==11'))==4
assert before=={str(p):sha(p) for p in protected}

qa=dict(input_run_count=29,raw_rebinding_checks=len(checks),raw_rebinding_records=checks,
    same_threshold_N10_production_energy_regression_pass=True,
    max_same_threshold_baseline_energy_difference=max(abs(r['Delta_difference']) for r in baseline_rows),
    N9_all_five_settings_present=True,N10_four_settings_present=True,
    N10_candidate_delta_ranges={key:float(g.Delta_bar.max()-g.Delta_bar.min()) for key,g in K.groupby('candidate')},
    N9_t_max_abs_shift=float(T[T.N==9].projected_shift_from_S0.abs().max()),
    N10_t_max_abs_shift=float(T[T.N==10].projected_shift_from_S0.abs().max()),
    figure4_source_supported_Nle9=17,figure4_source_supported_N10=2,figure4_target_inspection_pending_N10=3,
    figure4_no_new_N11_windows=4,new_family_weights_computed=False,new_final_PD_classes_computed=False,
    protected_manuscript_files_unchanged=True,exported_figures=exports)
(OUT/'QA.json').write_text(json.dumps(qa,indent=2),encoding='utf8')
(OUT/'input_SHA256.json').write_text(json.dumps(hashes,indent=2,ensure_ascii=False),encoding='utf8')
print(json.dumps({k:v for k,v in qa.items() if k!='raw_rebinding_records'},indent=2))
