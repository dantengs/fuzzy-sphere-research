"""Recover already saved per-N root histories; no new eigenproblem is solved."""
from pathlib import Path
import csv,json,hashlib,tomllib
import matplotlib.pyplot as plt
from paper_style import configure,save,size_legend,COLORS,MARKERS

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'bootstrap_bridge_20261021'/'internal'/'tuning_root_scan_evidence.json'
OUT=ROOT/'tuning_details'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    OUT.mkdir(exist_ok=True);configure();data=json.loads(SOURCE.read_text(encoding='utf-8'))
    rows=[];summary=[];receipts=[]
    for r in data['per_N']:
        n=r['N'];s=r.get('source')
        if s:
            p=Path(s);assert p.exists()
            origin=json.loads(p.read_text(encoding='utf-8')) if p.suffix=='.json' else tomllib.loads(p.read_text(encoding='utf-8'))
            original_points={(round(float(x['g']),14),round(float(x['F']),14)) for x in origin['points']}
            assert all((round(float(x['g']),14),round(float(x['F']),14)) in original_points for x in r['points'])
            receipts.append({'N':n,'source':s,'sha256':sha(p),'points_verified_against_original_receipt':True})
        else:
            receipts.append({'N':n,'sources':r.get('sources',[]),'scope':'N11 narrative/signed approval plus frozen anchor receipt, not a final narrow-bracket certificate'})
        for p in r['points']:
            rows.append({'N':n,'g':float(p['g']),'F':float(p['F']),'Delta_stress':3+float(p['F']),
                         'selected_g':r['g_selected'],'source':s or ';'.join(r['sources']),
                         'receipt_kind':r['receipt_kind']})
        summary.append({'N':n,'saved_samples':len(r['points']),'g_min':min(x['g'] for x in r['points']),
                        'g_max':max(x['g'] for x in r['points']),'selected_g':r['g_selected'],
                        'F_selected':r['F_selected_reported'],'minimum_neighbor_overlap':r.get('minimum_nearest_anchor_overlap',r.get('minimum_overlap_from_recomputed_g_0p98'))})
    assert len(rows)==58
    for name,rs in [('all_saved_tuning_F.csv',rows),('tuning_summary.csv',summary)]:
        with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
    fig,axes=plt.subplots(1,2,figsize=(178/25.4,76/25.4))
    for n in range(5,13):
        r=sorted([x for x in rows if x['N']==n],key=lambda x:x['g'])
        axes[0].plot([x['g'] for x in r],[x['F'] for x in r],color=COLORS[n],marker=MARKERS[n],lw=.65,ms=3.6 if n!=10 else 5.2)
        s=next(x for x in summary if x['N']==n)
        axes[1].plot(n,s['F_selected']*1e6,color=COLORS[n],marker=MARKERS[n],ls='none',ms=4 if n!=10 else 5.5)
    axes[0].axhline(0,color='.65',lw=.7);axes[0].set_xlabel(r'$g=V/U$');axes[0].set_ylabel(r'$F(g)=\Delta_{\rm stress}-3$')
    axes[0].set_title('(a) Already saved tuning samples');size_legend(axes[0],list(range(5,13)),loc='lower right')
    axes[1].axhline(0,color='.65',lw=.7)
    for y in [-10,10]:axes[1].axhline(y,color='.65',lw=.7,ls='--')
    axes[1].set_ylim(-12,12);axes[1].set_xticks(range(5,13));axes[1].set_xlabel(r'$N_{\rm orb}$');axes[1].set_ylabel(r'$10^6 F(g_*)$')
    axes[1].set_title('(b) Final matching residuals')
    fig.subplots_adjust(left=.10,right=.98,bottom=.25,top=.86,wspace=.35)
    fig.text(.10,.055,'58 saved points, N5-12; connecting lines guide the eye.\nN6 wide scan is separate; N11 used interpolation plus a fresh-g check.',fontsize=7)
    save(fig,OUT/'Saved_tuning_details')
    q={'source_audit_sha256':sha(SOURCE),'saved_rows':len(rows),'new_eigensolves':0,'original_receipts':receipts,
       'max_abs_final_F':max(abs(x['F_selected']) for x in summary),'F_to_Delta_identity':'Delta_stress=3+F',
       'does_not_supply_other_scalar_spectra_or_correlators':True}
    (OUT/'QA.json').write_text(json.dumps(q,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
