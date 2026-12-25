"""Inventory existing SO5 OPE/CB data. No new fit, ED or operator action.
Published values retain their point, phase and convention labels.
"""
from pathlib import Path
import csv,json,hashlib,shutil
from collections import Counter
BASE=Path(__file__).resolve().parent;ROOT=BASE.parents[1]
DATA=BASE/'ope_sources';DATA.mkdir(exist_ok=True)
def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (BASE/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
paths={
 'N11_four_channels.csv':ROOT/'ope_route/results/n11_gstar/n11_four_paper_channels.csv',
 'N11_SSS.csv':ROOT/'ope_n11_singlet_route/results/n11_core/core_singlet_calibration.csv',
 'N11_STT_singlet_insertion.csv':ROOT/'ope_n11_singlet_route/results/n11_tensor/tensor_STT_calibration.csv',
 'N11_tensor_insertion.csv':ROOT/'ope_tensor_n11/results/complete/n11_tensor_complete.csv',
 'N12_leading.csv':ROOT/'analysis/n12_deeper_20261012/tables/OPE_leading.csv',
 'N12_towers.csv':ROOT/'analysis/n12_deeper_20261012/tables/OPE_towers.csv',
 'N12_matrix_elements.csv':ROOT/'analysis/n12_deeper_20261012/tables/OPE_matrix_elements.csv',
 'Nle11_OPE_points.csv':ROOT/'.agent-worktrees/ope-extrapolation-20260925/review/ope_extrapolation_20260925/input_points.csv',
 'Nle11_OPE_fits.csv':ROOT/'.agent-worktrees/ope-extrapolation-20260925/review/ope_extrapolation_20260925/fit_results.csv',
 'bootstrap_local_lambda19_parameters.csv':Path('E:/CodeXFiles/fuzzy sphere技术学习/dqcp_reproduction/dqcp_analysis/reference/bootstrap_lambda19_parameters.csv'),
 'bootstrap_local_lambda19_roots.csv':Path('E:/CodeXFiles/fuzzy sphere技术学习/dqcp_reproduction/dqcp_analysis/reference/bootstrap_lambda19_roots.csv'),
 'bootstrap_local_raw57.csv':Path('E:/CodeXFiles/fuzzy sphere技术学习/dqcp_reproduction/dqcp_analysis/full_spectrum_inputs_20260905_v1/bootstrap_lambda19_roots_raw57.csv'),
 'bootstrap_local_ope_vectors.csv':Path('E:/CodeXFiles/HunteringDQCP_V3/JHEP_vst_mixing_draft_20260828/data/dqcp_lambda19_ope_weights.csv')}
manifest=[]
for name,p in paths.items():
    assert p.is_file(),p
    shutil.copyfile(p,DATA/name);manifest.append(dict(snapshot=name,source_path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
old=table(DATA/'N11_four_channels.csv');n12=table(DATA/'N12_leading.csv');fits=table(DATA/'Nle11_OPE_fits.csv');points=table(DATA/'Nle11_OPE_points.csv')
core=table(DATA/'N11_SSS.csv')[0];st=table(DATA/'N11_STT_singlet_insertion.csv')[0];tt=table(DATA/'N11_tensor_insertion.csv')[0]
assert abs(float(core['signed_phi_phi_S_raw'])-float(old[0]['finite_size_ope_estimate']))<1e-12
assert abs(float(st['signed_STT_TF_raw'])-float(st['signed_STT_TG_raw']))<1e-10
assert abs(float(tt['TTT_isometric_F'])-float(tt['TTT_isometric_G']))<1e-10
rows=[]
cb27={'phi_phi_S':.320,'phi_phi_T14':1.260,'phi_phi_J':.765,'phi_phi_stress':.351}
oldchannels={'phi_phi_S':'phi_phi_SO5_singlet_S','phi_phi_T14':'phi_phi_SO5_14_tensor_T','phi_phi_J':'phi_phi_SO5_current_J','phi_phi_stress':'phi_phi_spacetime_stress'}
newchannels={'phi_phi_S':'phi_phi_S','phi_phi_T14':'phi_phi_T14','phi_phi_stress':'phi_phi_stress'}
for key in cb27:
    val11=float(next(r['finite_size_ope_estimate'] for r in old if r['channel']==oldchannels[key]))
    val12=next((float(r['finite_N_estimate']) for r in n12 if r['evidence']=='raw' and r['channel']==newchannels.get(key,'')),None)
    inf=next(float(r['a_infinity']) for r in fits if r['channel']==key and r['endpoint_N']=='11' and r['model']=='a+b/N' and r['sizes']=='6;7;8;9;10;11')
    available_sizes=sorted({int(r['N']) for r in points if r['channel']==key})
    rows.append(dict(channel=key,fuzzy_N11=val11,fuzzy_N12=val12,existing_N6to11_linear_extrapolation=inf,bootstrap_published_Lambda27=.351 if key=='phi_phi_stress' else cb27[key],
      bootstrap_source='https://arxiv.org/pdf/2606.09985#page=13',bootstrap_point='cone_apex_gaps_sprime_4_tprime_4_Delta_phi_0.617',
      fuzzy_available_sizes=';'.join(map(str,available_sizes))+(';12' if val12 is not None else ''),
      data_status='N12_missing_requires_half_sector_density_rank1' if key=='phi_phi_J' else 'leading_magnitude_data_available',
      comparison_status='not_ready_stress_definition_or_square_ambiguity' if key=='phi_phi_stress' else 'reference_comparison_possible_after_common_CG_and_point_scope_check',
      note='2026 footnote takes sqrt of 2023 stress 0.121; authors explicitly say value needs confirmation. No automatic sqrt of our coefficient applied.' if key=='phi_phi_stress' else
          'N11/N12 are finite-N magnitudes; archival extrapolation is model-conditional, not a certified fixed-point number.'))
extra=[('SSS',float(core['signed_SSS_raw']),'Gamma2-anchored S phase; vacuum-subtracted calibrated singlet insertion','sss_over_vvt'),
       ('STT_singlet_insertion',float(st['signed_STT_TG_raw']),'same S phase; independent density/pair singlet insertion','stt_over_vvt'),
       ('STT_tensor_insertion',float(tt['STT_cross_G_Sraw']),'T14 local tensor insertion; cross-insertion finite-N difference retained','stt_over_vvt'),
       ('TTT_trace',float(tt['TTT_trace_G']),'trace Clebsch convention','ttt_over_vvt'),
       ('TTT_isometric',float(tt['TTT_isometric_G']),'isometric Clebsch convention; no continuum estimate','ttt_over_vvt')]
params={r['quantity']:r for r in table(DATA/'bootstrap_local_lambda19_parameters.csv')}
for name,value,note,ratio in extra:
    rows.append(dict(channel=name,fuzzy_N11=value,fuzzy_N12=None,existing_N6to11_linear_extrapolation=None,bootstrap_published_Lambda27=None,
       bootstrap_source='local mixed-VST Lambda19 parameter snapshot',bootstrap_point='Delta_v=0.607015798837;Delta_s=2.239522314100;Delta_t=1.446439376570',
       fuzzy_available_sizes='corrected routes documented N10,N11 only',data_status='finite_N10_N11_proxy_available_N12_not_computed',comparison_status='requires_matching_CG_phase_ratio_and_more_sizes',
       bootstrap_ratio_name=ratio,bootstrap_local_ratio_Lambda19=float(params[ratio]['lambda19']),note=note))
towers=table(DATA/'N12_towers.csv');raw=[r for r in towers if r['context'].startswith('raw') and float(r['Delta'])>1e-8]
assert len(raw)==28
rows += [dict(channel='higher_phi_phi_s_t_and_spin2_singlet',fuzzy_N12=None,fuzzy_available_sizes='N12 full saved window',
   data_status='28_nonvacuum_raw_ratios_plus_projected_threshold_towers',comparison_status='not_ready_without_primary_parity_assignment_and_bootstrap_root_component_convention',note='28 rows include descendants and numerical small values; no s-prime/t-prime naming.'),
 dict(channel='mixed_higher_vector_phi_s_vprime_or_phi_t_vprime',fuzzy_N12=None,fuzzy_available_sizes='N12',data_status='raw_43x43_and_projected_Gamma2_rank0_matrices_available',
   comparison_status='matrix_elements_not_channel_normalized_CFT_OPE',note='Higher vector mixed channels need identified external states and channel CG normalization.'),
 dict(channel='phi_phi_higher_L1_current_or_L3_operator',fuzzy_N12=None,fuzzy_available_sizes=None,data_status='not_in_N12_OPE_outputs',comparison_status='needs_density_rank1_rank3_action_and_validation',note='KK current generator matrices are SO5 singlet, not the vector-density OPE insertion.'),
 dict(channel='vprime_vprime_s_or_t_t_tprime_or_stress_s_stress',fuzzy_N12=None,fuzzy_available_sizes=None,data_status='not_in_current_N12_task',comparison_status='needs_additional_insertions_and_selected_external_states',note='No claim of absence from every historical exploratory matrix; no normalized audited current output found.')]
write('OPE_data_availability',rows);write('OPE_source_manifest',manifest)
bootstrap_sources=[
 dict(source='2303.08844',kind='Ising Table I method/example',url='https://arxiv.org/pdf/2303.08844#page=4',same_SO5_CFT=False,numerical_SO5_reference=False),
 dict(source='2310.08343v3',kind='published mixed VST four signed ratios',url='https://arxiv.org/pdf/2310.08343#page=6',same_SO5_CFT='SO5 tricritical boundary at Delta_v_input0.630',numerical_SO5_reference=True,note='Printed values and signs are retained; this point is not the local0.607 Lambda19 snapshot.'),
 dict(source='2606.09985',kind='leading phi-phi coefficients and higher spectrum',url='https://arxiv.org/pdf/2606.09985#page=13',same_SO5_CFT='candidate multicritical cone; given gaps',numerical_SO5_reference=True,note='Table2/4 + AppendixA. stress Table2 footnote has square-root ambiguity; higher coefficients include gap artifacts/weak roots.'),
 dict(source='local_Lambda19_snapshot',kind='3dimensions+4OPEratios+43filteredroots+57rawroots+vectors',url=None,same_SO5_CFT='separate mixed VST extremal solution',numerical_SO5_reference=True,note='lambda_eff is mixed-channel norm, not individual lambda_phi_phi_O; external point is0.6070158.')]
write('bootstrap_sources',bootstrap_sources)
assert len(table(DATA/'bootstrap_local_raw57.csv'))==57
counts=dict(raw_bootstrap_roots=len(table(DATA/'bootstrap_local_raw57.csv')),filtered_bootstrap_roots=len(table(DATA/'bootstrap_local_lambda19_roots.csv')),
    bootstrap_vector_rows=len(table(DATA/'bootstrap_local_ope_vectors.csv')),N12_nonvacuum_raw_tower_rows=len(raw),N12_matrices=len(table(DATA/'N12_matrix_elements.csv')))
(BASE/'ope_summary.json').write_text(json.dumps(dict(status='data_availability_confirmed_not_final_OPE_agreement_test',counts=counts,leading=rows[:4],additional=rows[4:],bootstrap_sources=bootstrap_sources),ensure_ascii=False,indent=2),encoding='utf-8')
coverage=json.loads((BASE/'spectrum_coverage/summary.json').read_text())
missing=table(BASE/'spectrum_coverage/N12_missing_rows.csv');blank=table(BASE/'spectrum_coverage/paper_PD_blank_rows.csv')
single=next(r for r in blank if r['paper_Delta']=='4.515')
def mdt(rr,cols):
    def fmt(v):return '—' if v is None else f'{v:.9g}' if isinstance(v,float) else str(v).replace('|','/')
    return '\n| '+' | '.join(label for k,label in cols)+' |\n| '+' | '.join('---' for _ in cols)+' |\n'+'\n'.join('| '+' | '.join(fmt(r.get(k)) for k,label in cols)+' |' for r in rr)+'\n'
missinggroups=[]
for rep,L in sorted({(r['rep'],int(r['paper_L'])) for r in missing}):
    rr=[r for r in missing if r['rep']==rep and int(r['paper_L'])==L]
    missinggroups.append(dict(rep=rep,L=L,count=len(rr),paper_Deltas=', '.join(r['paper_Delta_printed']+r['paper_parity']+(' '+r['paper_PD'] if r['paper_PD'] else ' ?') for r in rr)))
report=['# SO(5) OPE 数据可用性与 Table VI 逐行覆盖审计','',
 '结论：有制作 bootstrap/fuzzy-sphere 系统对照所需的基础数据，但目前不足以把所有通道都填成“无限尺寸且已认证的 OPE 系数”。历史 N10 复现了目标 Table VI 的全部谱行；当前 N12 扩谱并未覆盖整张表，也没有严格确定新的 P/D 身份。',
 '', '## 1. OPE 对照来源与可比范围','',
 '[Ising 文献 Table I](https://arxiv.org/pdf/2303.08844#page=4) 可借鉴通道、两种数值方法及误差的表格结构，不能把其 Ising 数值直接作为 SO(5) 的 bootstrap 列。',
 '[2026 SO(5) bootstrap 文献](https://arxiv.org/pdf/2606.09985#page=13) 的 Table2 给出四个 leading φφO 数值，Table4 给出不同 gap 假设下的结果；[2024 混合 VST 文献](https://arxiv.org/pdf/2310.08343#page=6) 给出四个 OPE 比值。它们对应不同输入点和假设，不能无标签混为一个 bootstrap 数据集。',
 '为避免内部 T14 和时空 stress 混淆，以下用 T14 表示内部对称无迹张量，stress 表示时空应力张量。数值表是可用性盘点，不是已完成的误差百分比比较。',
 mdt(rows[:4],[('channel','通道'),('fuzzy_N11','已有 N11'),('fuzzy_N12','本次 N12'),('existing_N6to11_linear_extrapolation','旧 N6–11 线性外推'),('bootstrap_published_Lambda27','公开 bootstrap Λ27')]),
 'N12 φφJ 尚未计算；当前 current 扇区的 KK 是 singlet 生成元，不等于用于 φφJ 的 vector-density rank1 插入。N≤11 四通道的多尺寸点和模型敏感性已存档，故可以制作 leading 对照；本轮没有更新 OPE 外推。',
 'stress 通道有具体来源问题：2023 SO(5) 文献 TableIII 印为0.121(8)，2026文献 Table2脚注按其平方根改引为约0.348，且明确说原值需作者确认。因此我们没有对0.132/0.136自行取平方根，也没有以0.351直接计算它们的百分比偏差。此项须先核对 f 与 f²、两点函数、CG和 central-charge 约定。',
 '## 2. 更多 OPE 的现有数据','',
 mdt(rows[4:9],[('channel','量'),('fuzzy_N11','N11有限 N代理'),('bootstrap_ratio_name','本地可对照比值'),('bootstrap_local_ratio_Lambda19','本地Λ19比值')]),
 'SSS、STT、TTT 的修正局域插入路线至少有 N10/11 结果；N12本次未做这些插入。STT有独立singlet与tensor插入，两种有限N代理并非完全相同。TTT保存trace和isometric CG两种约定，不能挑一个数直接接bootstrap列。四个混合比值还需统一 CG 和S/T相位；两个尺寸不够建立可靠连续极限。',
 f'本地另有 {counts["raw_bootstrap_roots"]} 个原始 bootstrap 根、{counts["filtered_bootstrap_roots"]} 个过滤后根和带 OPE 向量的存档。lambda_eff 是多个外态通道的向量范数，不能当作单个 φφO 系数。',
 '本次N12新增的28条非真空原始φφ塔幅度比和2566条矩阵记录仍包括后裔、未指认态及数值小量。高阶vector混合OPE目前是矩阵信息，专门通道的外态、CG和归一化仍需整理；不是任意高阶三点系数都已计算。',
 '## 3. Table VI 的完整谱覆盖','',
 '[2306.16435 第16页 Table VI](https://arxiv.org/pdf/2306.16435#page=16) 的实际印刷内容为129行：23 P、76 D、30个空白P/D（含真空，29个非真空未指认）。正文另处写的137不能替代本页逐行计数。',
 '历史N10的同表示、L、物理宇称内能量秩逐一对上129/129行，误差仅为论文三位小数的舍入（最大0.000499626）。这证明历史数值谱已覆盖，包括34个L3谱行；不等于所有波函数仍在本地或已完成所有OPE。',
 '当前N12有108行条件性排序对应，107行仍在Δ≤5.5；论文(14,L3,−,5.500)的对应N12Δ为5.525860423，已保存但跨出这个展示窗。N12真宇称和跨N波函数指纹尚缺，所以这些仅是同C2,L秩的条件对应。',
 '以下21个目标条目没有本次N12谱。表中Δ为论文N10的目标标签，不能要求N12能量相等：',
 mdt(missinggroups,[('rep','表示'),('L','L'),('count','缺失数量'),('paper_Deltas','论文Δ与宇称/P-D标签')]),
 '其中35′全部4个缺失；其余17个来自(0,1)L3目标块未算。缺失的论文primary包括(10,L3,+,4.215)、(35,L3,−,4.622)、(35′,L2,+,4.692)。',
 '## 4. 是否确定了新的 primary 或 descendant','',
 '没有严格确定新的P/D身份。108个N12对应中，45个算过原始KK源列，63个只有谱；16个已保存L3对应均没有KK源列，L3完整下降还需要L4目标。',
 '对于29个非真空空白条目：21个有N12条件谱对应，8个没有；21个中20个未计算KK源列，只有以下一个获得低K和能量窗口支持：',
 mdt([single],[('paper_rep_printed','表示'),('paper_L','L'),('paper_parity','论文宇称'),('paper_Delta','论文Δ'),('N12_Delta','N12原始Δ'),('N12_raw_K2','原始K²'),('N12_projected_sigma_E','投影σE'),('N12_projected_dominant_weights','主导权重')]),
 '该态只能称为primary候选。它未确定N12物理宇称，尚无跨N态指纹或完整conformal-family验证；也没有把其他未入低K子空间的态自动判为descendant。',
 '历史有限窗KK有11个未指认态的primary-subspace支持及6个后裔主导诊断，但这些并不是新的确定身份。一个具体校验反例是：论文76个D中有12个被历史KK诊断标为primary-subspace-supported。因此不可将“低K”直接翻译成P。',
 '## 5. 可复核文件','',
 'OPE_data_availability.csv、bootstrap_sources.csv、OPE_source_manifest.csv保存OPE数据及来源；spectrum_coverage/table_vi_coverage.csv逐行列出129条谱的N10和N12证据；N12_missing_rows.csv列21条缺失；paper_PD_blank_rows.csv保留30个空白，包括单列真空。源PDF及渲染页保留在papers/与spectrum_coverage/。',
 '本轮仅检索文献、读取既有数据并做小型表格审计，没有新集群任务、没有求谱或算符matvec。','']
(BASE/'REPORT.md').write_text('\n'.join(report),encoding='utf-8')
write('paper_manifest',[dict(file=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in sorted((BASE/'papers').glob('*.pdf'))])
print(json.dumps(dict(status='passed',OPE_entries=len(rows),bootstrap_counts=counts,tableVI=coverage['all'],report=str(BASE/'REPORT.md')),ensure_ascii=False,indent=2))
