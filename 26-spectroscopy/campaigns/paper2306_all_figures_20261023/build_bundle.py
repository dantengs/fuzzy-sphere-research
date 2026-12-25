"""Assemble already-verified own-data figures/tables and explicit gap pages.
Run with Python containing pypdf and reportlab. No original-paper figure is merged.
"""
from pathlib import Path
import csv,hashlib,html,json
from pypdf import PdfReader,PdfWriter
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import simpleSplit

ROOT=Path(__file__).resolve().parent
META=ROOT/'bundle_metadata'
FIGS=[
 ('1','Fuzzy sphere and RG scenarios','conceptual/theoretical', 'source_theory/Figure01_conceptual','source_theory/Figure01_parameters.json'),
 ('2','Analytical RG and singlet flow','analytical illustration', 'source_theory/Figure02_analytical','source_theory/Figure02_curves.csv'),
 ('3','Order parameter and finite-size scaling','adopted unannotated version; 211 measurements, N5-12 FSS','Fig03_final/Fig03','Fig03_final/data/source_data_211_points.csv'),
 ('4','Conformal families, own N5-11 data','own accepted subset + diagnostics','spectrum_ope/outputs/Fig04_conformal_families','spectrum_ope/outputs/Fig04_source.csv'),
 ('5','Conformal diagnostics versus coupling','partial; off-reference candidates','scan_figures/outputs/Fig05_available_coupling_diagnostics','scan_figures/outputs/scan_source_all.csv'),
 ('6','Singlet coupling and size dependence','partial; fixed-g panel has only N6,N10','scan_figures/outputs/Fig06_available_singlet_drift','scan_figures/outputs/scan_source_all.csv'),
 ('7','Low-irrep gaps versus coupling','partial; off-reference candidates','scan_figures/outputs/Fig07_available_low_irrep_candidates','scan_figures/outputs/scan_source_all.csv'),
 ('8','Shared running-coupling data collapse','not drawn: common grid/identity missing',None,None),
 ('9c','Four finite-N OPE channels','finite-N OPE complete; 9b integral data available, angular/antipodal missing','spectrum_ope/outputs/Fig09c_common_axis','spectrum_ope/outputs/Fig09c_source.csv')]
TABLES=[
 ('I','Singlet matched-coupling grid','7/42 cells available; N6 candidates','scan_figures/outputs/TableI_S_matched_grid'),
 ('II','Low primary finite-N spectrum','30 certified P tracks incl controls + 1 unresolved','spectrum_ope/outputs/TableII_low_primary_finiteN'),
 ('III','OPE finite-N values and limits','4 finite-N channels; only 1 conditional stable limit','spectrum_ope/outputs/TableIII_four_OPE_finiteN_and_limits'),
 ('IV','SO(5)/Sp(2) representation theory','theory; explicit Eq.(A2) X1/X2 convention','source_theory/TableIV_group_theory_EqA2'),
 ('V','Matched-coupling descendant diagnostics','38/210 cells; mostly N6 + 3 saved stress points','scan_figures/outputs/TableV_available_descendant_diagnostics'),
 ('VI','Own available low N10 eigenlevels','129 levels; 80 conservative P/D identities','spectrum_ope/outputs/TableVI_all_low_levels_N10')]


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def text_page(name,title,paragraphs):
    p=META/name;c=canvas.Canvas(str(p),pagesize=A4)
    w,h=A4;y=h-65
    c.setTitle(title);c.setFont('Times-Bold',18);c.drawString(45,y,title);y-=36
    for text in paragraphs:
        c.setFont('Times-Roman',11)
        for line in simpleSplit(text,'Times-Roman',11,w-90):
            c.drawString(45,y,line);y-=15
        y-=13
        assert y>55,'Status page overflow'
    c.setFont('Times-Italic',8);c.drawString(45,35,'Own-data redraw | updated 2026-10-24 | No missing numerical data replaced by paper values')
    c.save();return p


def merge(items,dest):
    writer=PdfWriter();book=[]
    for title,p in items:
        p=Path(p);assert p.is_file(),p
        n=len(PdfReader(str(p)).pages)
        start=len(writer.pages);writer.append(str(p),outline_item=title)
        book.append({'title':title,'source':str(p.relative_to(ROOT)),'first_page':start+1,'pages':n,'sha256':sha(p)})
    writer.add_metadata({'/Title':dest.stem,'/Subject':'Own-data redraws with explicit partial coverage and missing data','/Author':'SO(5) fuzzy-sphere analysis'})
    with dest.open('wb') as f:writer.write(f)
    assert len(PdfReader(str(dest)).pages)==sum(x['pages'] for x in book)
    return book


def coverage_csv():
    panels=[]
    for f,ps,status in [('1',['a','b'],'theory'),('2',list('abcd'),'theory'),('3',list('abc'),'missing'),
                        ('4',list('abc'),'own accepted finite-N subset'),('5',list('abcd'),'partial candidates'),
                        ('6',list('ab'),'partial'),('7',list('abcd'),'partial candidates'),
                        ('8',list('abcd'),'missing'),('9',['a','b'],'missing'),('9',['c'],'finite-N OPE; limit partial')]:
        if f=='3':status='complete g=0-2 N5-12 direct measurements; finite-window FSS'
        if f=='9' and ps==['a','b']:
            panels.append({'Figure':'9','panel':'a','status':'missing angular correlator'})
            panels.append({'Figure':'9','panel':'b','status':'integral estimator derived from new zero modes; antipodal missing; not yet plotted'})
            continue
        for p in ps:panels.append({'Figure':f,'panel':p,'status':status})
    assert len(panels)==29
    with (ROOT/'PANEL_COVERAGE.csv').open('w',encoding='utf-8-sig',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(panels[0]));wr.writeheader();wr.writerows(panels)
    return panels


def main():
    META.mkdir(exist_ok=True)
    fc=text_page('figures_cover.pdf','SO(5) fuzzy sphere: own-data figure atlas',[
        'Reference: arXiv:2306.16435v3 (28 January 2024), 9 figures and 6 tables. The reference PDF was used only for structure, equations and definitions; its numerical points and figure images are not included in this atlas.',
        'Source: frozen blind v0.3.4, N=5-11; curated spectra and OPE identities; existing genuine Zhou/Tcc scans; and 211 unique user-completed direct m=Q/N measurements for N5-12, including the completed wide-grid N12 batch. This redraw submitted no new cluster job.',
        'Conventions: spectral Delta=2(E-E0)/(EJ-E0). Tuned points retain actual g(N). Figure 3 now has a complete common N5-12 grid over g=0-2; the spectral scans for Figures 5-8 remain partial.',
        'Figures 1-2 are conceptual/analytical illustrations, not numerical evidence. Figure 4 is an accepted own-data subset. Figures 5-7 are partial and contain off-reference candidates. Figure 9c has all four finite-N channels, with no unvalidated continuum fit.',
        'Figure 3 uses directly measured variance and transition amplitudes. Its exponent panel fits fixed-g N5-12 series on 24 common couplings over 0-2. These are finite-window effective exponents; size-window comparisons and source data accompany the figure.',
        'Figure 8 and angular/antipodal correlators remain unavailable. Figure 9b spatial-integral data can now be obtained as m^2/A_phi^2 from the new zero modes; its numerical estimator is derived but not yet plotted. Status pages explain the remaining gaps.'])
    figitems=[('Scope and conventions',fc)]
    gap3=text_page('Figure03_missing.pdf','Figure 3: unavailable counterpart',[
        '(a) Missing common-g, multi-N ground-state order-parameter variance m^2.',
        '(b) Seven Z_phi values exist in the production angular-mode convention, but their conversion to the paper order parameter is not certified by the historical package-content provenance. They also lie at different tuned g(N), not a common g grid.',
        '(c) No fixed-g multi-N series for the two order-parameter estimators. Different tuned couplings may not be combined as one fixed-g scaling sequence.'])
    gap8=text_page('Figure08_missing.pdf','Figure 8: no validated data collapse',[
        'The broad N6 scan and sparse other-size tuning points do not provide the common multi-N, multi-g grid and certified identities needed for a defensible shared running-coupling fit.',
        'No paper fit coefficients were reused. No running coupling was defined from the same observable merely to force a collapse.',
        'Required: comparable scalar gaps for several sizes on a shared coupling grid; source identities and normalization; fitted initial-coupling map, affine gauge, windows, residuals, uncertainty and degeneracy analysis.'])
    gap9=text_page('Figure09ab_missing.pdf','Figure 9a/b: updated correlator coverage',[
        'No accepted normalized angular ground-state two-point function C^V(theta) was found in the bounded local/cluster search.',
        'The antipodal estimator remains missing. The spatial integral is now available from the exact zero-mode identity I=<m_i^2>/A_phi^2 for a rotationally invariant vacuum and scalar phi. All 211 values agree with the native Gamma normalization ratio within 1.6e-14; no truncated excited-state sum is used.',
        'Integral finite-N inverse-CFT estimators are recorded in other_figures_readiness_20261024. No continuum extrapolation or final Figure 9b plot has yet been produced. They cannot reconstruct the angular curve or its antipodal value.',
        'The original Figure 9 caption and section do not explicitly specify g; a future own-data correlator must state its actual coupling. The next page presents the available finite-N Figure 9c OPE counterpart.'])
    for num,title,status,stem,_ in FIGS:
        if num=='3' and stem is None:
            figitems.append(('Figure 3 missing data',gap3))
            related=ROOT/'scan_figures'/'outputs'/'Related_Fig03b_recorded_Zphi.pdf'
            if related.exists():figitems.append(('Related Figure 3b observable only (original convention)',related))
            continue
        if num=='8':figitems.append(('Figure 8 missing data',gap8));continue
        if num=='9c':figitems.append(('Figure 9a/b updated coverage',gap9))
        figitems.append((f'Figure {num}: {status}',ROOT/(stem+'.pdf')))
        if num=='5' and (ROOT/'tuning_details'/'Saved_tuning_details.pdf').exists():
            figitems.append(('Saved N5-12 tuning histories and residuals',ROOT/'tuning_details'/'Saved_tuning_details.pdf'))
    fb=merge(figitems,ROOT/'All_Figures.pdf')

    tc=text_page('tables_cover.pdf','SO(5) fuzzy sphere: own-data tables',[
        'All six source table numbers have counterparts. Empty numerical cells remain unavailable, never zero.',
        'Table I: 7/42 matched-grid cells. Table V: 38/210 cells: 35 N6 candidates and 3 stress values at g=.9 from saved N7/N8/N9 root histories. The J spin-2 indicator is unavailable.',
        'Table II: 30 certified P tracks including vacuum/current/stress controls plus one unresolved candidate. Table VI: 129 available N10 levels, with 80 conservative cross-N P/D identities; this count is not a full-Hilbert completeness certificate.',
        'Table III: four complete finite-N core OPE series; only the phi-insertion phi-phi-to-T structure has a conditional stable limit under the frozen model/window protocol. The three other limits are blank.',
        'Table IV is independently computed representation theory in the explicit Eq.(A2) X1/X2 convention. Published multiplicities agree after exchanging the two X labels relative to that equation.',
        'Appendices include 115 stable finite-N spectral tracks, 76 stable OPE channels, and the 3 spectral + 1 independent OPE conditional limits. Systematic envelopes are not Gaussian standard deviations.'])
    ti=[('Scope and limitations',tc)]+[(f'Table {n}: {s}',ROOT/(stem+'.pdf')) for n,_,s,stem in TABLES]
    for stem in ['Supplement_conditional_limits','Supplement_stable_115_spectra','Supplement_stable_76_OPE']:
        ti.append((stem.replace('_',' '),ROOT/'spectrum_ope'/'outputs'/(stem+'.pdf')))
    tb=merge(ti,ROOT/'All_Tables.pdf')
    panels=coverage_csv()
    cards=[]
    for num,title,status,stem,data in FIGS:
        body=f'<h2>Figure {num} · {html.escape(title)}</h2><p class="status">{html.escape(status)}</p>'
        if stem:
            body+=f'<a href="{stem}.pdf"><img src="{stem}.png" alt="Own-data Figure {num}: {html.escape(title)}"></a><p><a href="{stem}.pdf">PDF</a> · <a href="{stem}.svg">SVG</a> · <a href="{data}">Source data/parameters</a></p>'
            if num=='3':body+='<p><strong>当前采用版：无g*圈标、无y=3参考线。</strong> <a href="Fig03_final_20261024.zip">完整交付包ZIP</a> · <a href="Fig03_final/scripts/plot_fig3.py">独立绘图脚本</a> · <a href="Fig03_final/data/Fig03_panel_c.csv">c面板源数据</a> · <a href="Fig03_final/README.md">图注与复现说明</a> · <a href="../fig3_wide_redraw_20261024/Fig3_wide_all.pdf">附加拟合诊断图册</a></p>'
            if num=='9c':body+='<p><a href="../other_figures_readiness_20261024/README_其他图数据覆盖.md">其他图数据更新：9b积分分支现已可做，角曲线与对踵点仍缺数据</a></p>'
            if num=='5' and (ROOT/'tuning_details'/'Saved_tuning_details.pdf').exists():
                body+='<p><a href="tuning_details/Saved_tuning_details.pdf">追加：N5–12 已有调优58点与最终残差图</a> · <a href="tuning_details/tuning_summary.csv">调优采样汇总</a></p>'
        else:
            body+='<p>本轮不以理论曲线或论文数值补齐。详见 <a href="MISSING_DATA.md">缺项清单</a>。</p>'
            if num=='3':body+='<p>另提供已有 Z_phi 原生约定附图；它不代表已完成原文 m 振幅转换。</p><a href="scan_figures/outputs/Related_Fig03b_recorded_Zphi.pdf"><img src="scan_figures/outputs/Related_Fig03b_recorded_Zphi.png" alt="已有Zphi原生约定的七个点；不等同原文Fig3b"></a>'
        cards.append('<article>'+body+'</article>')
    tr=''.join(f'<tr><td>{n}</td><td>{html.escape(title)}</td><td>{html.escape(status)}</td><td><a href="{stem}.pdf">PDF</a></td></tr>' for n,title,status,stem in TABLES)
    page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>SO(5) 全部图表</title><style>body{font:16px/1.6 system-ui,sans-serif;margin:28px auto;padding:0 24px;max-width:1450px;background:#f7f8fa;color:#20252b}h1{font-size:28px}.links,a{color:#254f85}main{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:22px}article{padding:18px;background:white;border:1px solid #dce0e6;border-radius:8px}h2{font-size:18px;margin-top:0}img{width:100%;height:auto}.status{font-size:14px;color:#5b6470}table{border-collapse:collapse;width:100%;background:white}td,th{padding:10px;border:1px solid #dce0e6;text-align:left}@media(max-width:900px){main{grid-template-columns:1fr}}</style><h1>SO(5) 模糊球：本工作数据的全图表重绘</h1><p>固定参考 arXiv:2306.16435v3。所有曲线均为我们自己的数值或明确标注的纯理论示例；缺项保留。</p><p class="links"><a href="All_Figures.pdf">图册 PDF</a> · <a href="All_Tables.pdf">表册 PDF</a> · <a href="README_全部图表与数据缺口.md">中文总说明</a> · <a href="MISSING_DATA.md">尚缺数据与验收</a> · <a href="PANEL_COVERAGE.csv">逐面板覆盖 CSV</a> · <a href="review/INDEPENDENT_REVIEW.md">独立审查</a></p><main>'''+''.join(cards)+'''</main><h2>六张表及状态</h2><table><tr><th>Table</th><th>内容</th><th>覆盖</th><th>文件</th></tr>'''+tr+'''</table><p>数值数据、脚本、参数、输入哈希及校验收据位于对应子目录。原始生产结果和盲分析规则未被修改；本轮未提交新集群作业。</p></html>'''
    (ROOT/'index.html').write_text(page,encoding='utf-8')
    manifest={'reference':'arXiv2306.16435v3','updated':'2026-10-24','Fig3_new_direct_measurements':211,
              'Fig3_adopted_package':'Fig03_final','Fig3_gstar_highlights':False,'Fig3_y3_reference_line':False,
              'Fig3_delivery_sha256':{name:sha(ROOT/name) for name in ['Fig03_final_20261024.zip','Fig03_final/PROVENANCE.json','Fig03_final/scripts/plot_fig3.py']},
              'panel_counts':{'theory':6,'own_accepted_subset':3,'complete_direct_measurements':3,'partial':12,'missing':5,'total':29},
              'figure_book':fb,'table_book':tb,'tables':[{'id':n,'status':s,'pdf':stem+'.pdf'} for n,_,s,stem in TABLES],
              'outputs_sha256':{p.name:sha(p) for p in [ROOT/'All_Figures.pdf',ROOT/'All_Tables.pdf',ROOT/'index.html',ROOT/'PANEL_COVERAGE.csv',ROOT/'MISSING_DATA.md']},
              'original_paper_images_or_numerical_points_in_books':False,'new_cluster_jobs_submitted':False}
    (ROOT/'DELIVERY_MANIFEST.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'figure_book_pages':sum(x['pages'] for x in fb),'table_book_pages':sum(x['pages'] for x in tb),'panel_counts':manifest['panel_counts']},indent=2))


if __name__=='__main__':main()
