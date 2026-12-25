from pathlib import Path
import csv,hashlib,json
from collections import Counter

R=Path(__file__).resolve().parent
A=R/'primary_run';B=R/'primary_repro'
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
previous=rd(R.parent/'new_windows_handoff_20261030/checkpoint_SHA256_verification.csv')
input_checks=[]
for x in previous:
 if not x['run'].startswith('N10_'):continue
 p=Path(x['path']);actual=sha(p)
 input_checks.append(dict(path=str(p),expected=x['expected_sha256'],actual=actual,pass_sha=actual==x['expected_sha256']))
assert input_checks and all(x['pass_sha'] for x in input_checks)
(R/'original_input_integrity.json').write_text(json.dumps(input_checks,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
repro={p.name:sha(p)==sha(B/p.name) for p in A.iterdir() if p.is_file() and p.name!='MANIFEST.json'}
assert all(repro.values())
reg=json.loads((A/'old_baseline_primary_regression.json').read_text(encoding='utf8'))
summary=rd(A/'three_channel_summary.csv');raw=rd(A/'raw_primary_weights_all_copies.csv');channels=rd(A/'entire_target_channel_summary.csv')
blocks={x['block'] for x in raw if x['setting']=='S0'}
sets={tag:{x['phys_level_key'] for x in raw if x['setting']==tag and x['block'] in blocks and x['weight_gate_all3_pass']=='True' and x['P']!='0'} for tag in ['OLD_FULL','S0','T2','W1','W2']}
same=all(s==sets['S0'] for s in sets.values());assert same
qa=dict(original_N10_payloads_still_match_prior_audit=len(input_checks),old_baseline_rows=reg['rows'],old_baseline_max_primary_weight_error=reg['max_weight_error'],old_baseline_pass=reg['pass_regression'],
 outputs_byte_identical_on_repeat=repro,all_numerical_outputs_byte_identical=True,
 common_source_blocks=len(blocks),raw_copy_rows_per_new_window=sum(x['setting']=='S0' for x in raw),
 common_weight_gate_pass_raw_levels=len(sets['S0']),same_weight_gate_set_all_windows=same,
 target_channels_new_raw_weight_pass=sum(int(x['n_weight_gate_all3_pass']) for x in channels if x['setting']=='W2'),
 all_three_target_neighborhood_hi_bounds_below_0p9=all(float(x['max_conservative_upper_hi_over_raw_records'])<.9 for x in summary if x['setting']=='W2'),
 new_ED=0,new_matvec=0,new_cluster_jobs=0,new_full_descendant_classification=False,new_microscopic_crosswindow_overlap=False,
 physical_parity_input='old measured isolated-level anchors; high guarded labels propagated by exact KdagK symmetry and stable at 3 numerical graph tolerances; no new PH matvec',
 result='No new strict raw-primary admission can follow for the three target channels: all fail a necessary primary-weight gate even under conservative parity-independent bounds.')
(R/'QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
labels={'rep14_L1':'rep14 L1','rep30_L2':'rep30 L2','rep55_L2':'rep55 L2'}
lines=['N=10 新旧窗口的冻结盲规则 primary 权重重分析（2026-10-31）','',
 '结论：三个目标通道在当前图1的原始态P门槛上没有实质改善；新增四档中都没有达到0.90的目标原始态。',
 '本轮实际读入了新Julia小矩阵，并使用冻结v0.5.0的block_kk、primary_modes计算primary子空间、原始态权重与投影模式展宽。不是仅重画能量。',
 '候选和旧权重已见，因此称冻结盲规则的新窗口重分析，不称新的独立盲验证。','',
 '一、输入、代码与回归',
 '旧输入：blind_pd_pipeline/inputs/kk_export_20261021/export/N10及physics_Nle11_20261023/N10/parity.csv。',
 '新输入：N10_windows_20261030的S0/T2/W1/W2，逐窗保留，未将不兼容旧/新基底的矩阵直接拼接。旧完整30块作为回归和比较基线；新四档各7源块。',
 '冻结条件：g=0.9437；生成元系数(-678.8481390009279,647.4376803695121)；alpha=0.6157798463994382；E0=13.31739635387794；kappa_c=0.042169650342858224；raw gate=0.90。',
 '同时计算kappa_c/3、kappa_c、3kappa_c。没有用新窗口重新拟合kappa池，没有根据结果调参数。',
 f"冻结v0.5.0代码manifest核对通过；旧正式表269行的三档primary权重回归，最大绝对差为{reg['max_weight_error']}。",
 f"新N10四档{len(input_checks)}个原始payload在分析结束后再次核SHA，与此前独立审计一致，原始输入未被覆盖。",
 f"重复运行后，{len(repro)}个数值/协议输出逐字节一致；运行时间等非数值manifest字段不作为逐字节重复要求。",'',
 '二、相同副本范围的原始态最大primary权重',
 '下表在新四档共同具备的源块内比较；不是把某投影模式的dominant_weight当作整个primary子空间的wP。',
 '旧全数据还含s2_s2等其他副本，不能将这些额外副本的最大值与新两副本直接作扩窗差异。',
 '通道 | 旧共同范围 | S0 | T2 | W1 | W2 | 旧→W2（百分点）']
for label in labels:
 rr={x['setting']:x for x in summary if x['candidate']==label};v={k:float(x['max_raw_primary_weight']) for k,x in rr.items()}
 lines.append(labels[label]+' | '+' | '.join(f'{100*v[k]:.6f}%' for k in ['OLD_FULL','S0','T2','W1','W2'])+f" | {100*(v['W2']-v['OLD_FULL']):+.6f}")
lines += ['',
 'rep14 L1约87.26%，仍低于90%；rep30 L2约62.42%，基本不变；rep55 L2由约58.57%升至58.62%，增幅约0.048个百分点，仍远低于90%。',
 '三档kappa权重也均未过线。图1所需严格P的必要条件已经失败，因此本轮不能把这些原始能级补成严格P方点；后续冲突/家族复核不能消除这个必要门槛的失败。','',
 '三、保守上界：不依赖新增高能源的P标签',
 '对同C2、X的完整已保存KdagK，任何按物理P分块后被kappa阈值保留的方向，其lambda不超过2*kappa_thr*max(Delta_source)。因此，可用该更宽lambda谱空间给每个原始态的wP上界。',
 '这个上界不需要给新增高能源猜测P。对三个指定候选附近的混合原始能级，W2的最大上界如下（阈值取最宽3kappa_c；此处不是整个通道能区的上界）：']
for x in summary:
 if x['setting']=='W2':lines.append(f"{labels[x['candidate']]}：{float(x['max_conservative_upper_hi_over_raw_records']):.12f}")
lines += ['三个候选邻域的上界仍低于0.90，与直接权重的否定结论一致。这个界有时很松：例如rep14 L1的较低能级Delta≈4.659在中/宽阈值的界可超过0.90，不能据该界排除或认证那个能级；其直接冻结规则权重仍很小。全通道结果以entire_target_channel_summary.csv和逐态实际权重为准。数值舍入误差远小于目标候选与0.90的差距。','',
 '四、宇称证据与限度',
 '新source_parity是生产交换扇区标签，不能直接当物理P。本轮先以固定N/g/pair/L/C2/X下旧物理宇称表的唯一孤立能级作锚，再利用KdagK严格保存P、X的选择定则给连接到锚点的新增guarded源传播P。已知异P矩阵元噪声约1e-11；用固定数值规则，并在0.1/1/10倍传播容差下检查标签稳定性；没有矛盾。',
 '未连接到锚的分量保持unknown，不赋假P；逐行来源见physical_parity_input_provenance.csv。它不是新的微观PH算符测量，不单独用来新增严格P。上节不依赖高能源P标签的上界提供了目标通道未过线的独立数值检查。','',
 '五、原始态、投影模式与“改善”',
 '原始态能量是H本征值。投影primary候选的Delta_bar和sigma_Delta是线性组合的能量期望与展宽，不能直接当原始谱点或统计误差。target_projected_modes.csv保存了各窗各副本的真实新结果。',
 '投影模式能量仍相当稳定；典型sigma_Delta在rep30 L2约0.0574、rep55 L2约0.0818、rep14 L1约0.0630。没有出现纯度明显升高或展宽显著缩小的结果。',
 f"共同7源块在各窗均有236条副本级原始记录；{len(sets['S0'])}个去重原始态通过三档wP必要门槛，名单在旧共同范围及四新窗完全相同。这{len(sets['S0'])}不是新增或已完成最终审核的严格P目录。",'',
 '六、没有完成或不作的推断',
 '没有重算新四档完整后裔家族、harden/resolve最终P/D目录；没有计算跨窗微观重叠、完整相干Pq或OPE。新运行缺部分L3/L4源与相应家族路径，不能把旧相位基底矩阵直接拼进新窗口来伪造完整覆盖。',
 '本轮已足以回答三个通道是否改善到图1的raw P门槛：没有。它不构成“这些投影方向不存在”的判断，也不能仅凭稳定低权重就彻底定位有限N混合、生成元近似和截窗误差各自的来源。',
 '若后续要完整最终P/D目录，应先补适配后的物理标签/相位与家族路径，复用已有向量和矩阵，缺项再列定向收缩；无需为这次门槛结论重新做全套ED。','',
 '七、交付与环境',
 'primary_run/three_channel_summary.csv：三通道逐窗汇总。',
 'primary_run/target_raw_weights.csv：两支/各副本/三档kappa及保守上界。',
 'primary_run/projected_primary_modes.csv、target_projected_modes.csv：Delta_bar、sigma_Delta、K2、kappa及dominant_weight。',
 'primary_run/raw_primary_weights_all_copies.csv：所有实际计算的原始态权重；primary_subspaces_and_modes.npz保存Q与模式向量。',
 'primary_run/old_baseline_primary_regression.csv/json：旧基线回归。',
 'primary_run/physical_parity_input_provenance.csv、parity_propagation_checks.csv：物理P迁移、传播和unknown记录。',
 'primary_run/PROTOCOL.json、MANIFEST.json；QA.json；primary_repro/独立重跑。',
 'runtime/内为官方SHA验证的便携Julia 1.11.7，非系统安装。Python沿用3.10.12/numpy2.2.6/pandas2.3.3冻结环境。',
 '未提交集群作业、未进行新ED或matvec、未覆盖旧数值输入、未修改冻结源码或论文。']
(R/'N10新旧窗口盲规则重分析_报告.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8-sig')
print(json.dumps(dict(baseline=reg,repro_output_files=len(repro),all_byte_identical=all(repro.values()),same_weight_pass_set=same,common_weight_pass_raw_levels=len(sets['S0']),target_passes_W2=qa['target_channels_new_raw_weight_pass'],target_neighborhood_conservative_upper_check=qa['all_three_target_neighborhood_hi_bounds_below_0p9']),ensure_ascii=False))
