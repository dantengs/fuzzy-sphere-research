"""Register a planning-only follow-up in the existing local ledger; no cluster actions."""
from pathlib import Path
import json,tomllib

R=Path(__file__).resolve().parent
ROOT=R.parent
P=ROOT/'supplement_plan_20261029/ledger.toml'
d=tomllib.loads(P.read_text(encoding='utf8'))
if any(t['id']=='N10F00' for t in d.get('todo',[])):
    raise SystemExit('Follow-up already registered; edit ledger.toml, do not reinitialize.')

tasks=[]
def task(id,title,deps,scope,action,acceptance,deliverables,resource,mode,optional=False,conditional_after=''):
    tasks.append(dict(id=id,ws='WK',title=title,priority='P2' if optional else ('P0' if id in ['N10F00','N10F01','N10F02'] else 'P1'),
      status='optional' if optional else ('blocked' if deps else 'ready'),blocked_by=deps,scope=scope,kind='补算计划（尚未执行）',
      execution_phase=mode,action=action,acceptance=acceptance,deliverables=deliverables,resource=resource,
      launch_rule='任何集群新增计算先给具体配置，经用户确认再提交；提交后不轮询。',conditional_after=conditional_after,
      source=str(R/'N10新旧窗口盲规则重分析_报告.txt'),
      detail=f'范围：{scope}\n工作：{action}\n验收：{acceptance}\n交付：{deliverables}\n资源：{resource}\n条件依赖：{conditional_after or "无"}'))
task('N10F00','冻结对象、输入、物理标签及资源盘点',[],
 'N10 g=0.9437；三候选、两主副本、四档及独立控制',
 '按run/pair/L/C2/X/P/source/target SHA与index锁定q和原始能级；核查集群既有eig、targets、segment及旧恢复白名单，不重复恢复/求谱。列出新高能源P为传播标签而非新PH测量的现状；对正式完整分类所用列，安排直接PH验收或已验证的完整宇称扇区映射。选控制时区分标定控制与独立控制。',
 '输入齐全、Hamiltonian/基底/生成元指纹一致；旧269行权重回归与当前结果保留。不能用X或能量排序替代物理P和微观身份。未知向量或标签保持未知。',
 'input_binding_manifest.json；vector_and_parity_inventory.csv；controls_registry.csv；resource_inputs.csv',
 '只读本地优先；远端只读库存若需查询则单次，不轮询；本计划不执行远端操作。',
 '0：共享前置盘点')
task('N10F01','先完成已有小矩阵可做的独立诊断',['N10F00'],
 'S0/T2/W1/W2全部三候选及未参与标定的非零K后裔控制',
 '复用已保存Q、K谱和能量，计算KK阈值附近谱隙、sigma_Delta/局部同量子数能隙、(1−Pi_P)Dq与保存窗口R_K=D_tK−KD_s+K；相干计算保存窗口P像及其捕获/尾部界。冻结控制与数值容差规则，记录日期、文件哈希及已见信息。',
 '不在近零K候选上单独宣称对易关系通过；非零K后裔必须参与；不除以趋零的Kq。报告绝对量和固定尺度归一化量。保存窗口结果不冒充完整微观结果。',
 'local_gap_and_D_compatibility.csv；saved_window_RK_controls.csv；saved_P_images_and_bounds.csv；followup_protocol.json及SHA',
 '本机已有导出可完成；先量测代表块耗时与RAM，不预填统一预算。',
 '1：本地后处理')
task('N10F02','完整后裔家族的最小依赖闭包',['N10F00'],
 'C2=5/9/14；s0_s0、s1_s1优先，其他副本按实际冲突需求加入',
 '按冻结父模、multiplicity、真实P、family_max_level、Delta上限和margin逐条列父模→中间态→终态路径。区分L3/L4只是目标/中间态，还是需要独立primary判断的源。先查新L3 targets及旧冻结L0–L4/恢复文件，确认哪些已有向量可升为源；必须带齐需要的outgoing边。',
 '每个缺项绑定具体候选/竞争父族/路径；不能因“完整家族”笼统重做全部30块。L3源KK需L2/3/4目标，L4源KK需L3/4/5目标；仅为目标或中间态时不自动升级其自身KK。',
 'family_dependency_graph.csv；missing_vectors_vs_edges.csv；source_target_frontiers.csv；minimal_edge_requests.csv',
 '先做本地依赖图；缺新矩阵才走N10F04，确缺本征态才触发N10F06。',
 '1：本地依赖审计')
task('N10F03','导出跨窗微观重叠、Gram及物理P验收',['N10F01','N10F02'],
 '同N/g/pair/L的旧基线↔S0、S0↔T2、T2↔W2、W1↔W2；按候选闭包取块',
 '利用集群现有向量计算U_ab=V_a†V_b、两端Gram、能量/量子数表及两端SHA。先确认微观基底完全相同或提供可验证基底映射；近简并整簇比较。对新高能源物理P补直接PH残差或完整扇区映射证据；不能仅回报KdagK传播一致。微观向量留集群，只下载小矩阵。',
 'U大小与列序匹配，Gram/正交性和孤立态/整簇检查有数值依据；缺失方向与新增维数明确。按同一候选簇/共同低能空间比较，不能把新高能方向数增加当原簇不稳；副本映射是自检，不是独立统计测量。',
 'cross_window_U.npz；endpoint_Gram.npz；basis_identity_and_column_map.csv；physical_P_acceptance.csv；overlap_QA.json',
 '只U的数据量可精确估算；形成U需读微观向量并做矩阵乘法，核数、内存和时长按实际D与加载峰值核定后确认。',
 '2：既有向量上的内积/标签验收；非新ED')
task('N10F04','只补必要家族边及源目标闭合',['N10F02','N10F03'],
 '以依赖图确定的L3/L4及竞争父族路径为准',
 '复用已有源和target向量，补缺失约化矩阵元O1/O2及对应索引/规范信息。优先核对可由已验Hermitian共轭和CG得到的逆向保存窗口边；导出器和派生适配器独立存放，不改冻结代码。新增源全部必要outgoing边列明；基底不同先用N10F03映射。',
 '各条路径逐项闭合；真实P、角动量/表示、残差、完整简并簇及相位一致。由共轭得到的逆矩阵只认证其保存窗口矩阵元，不补造逆向源的全像Gram或覆盖；缺失不能填零。',
 'completed_family_edges；edge_provenance.csv；per_path_closure.csv；source_window_audit.json',
 '属于固定谱新增收缩；缺向量时仅该部分等待N10F06，其余可推进。具体块/nev/RAM/时长先给用户确认。',
 '3A：条件性定向算符收缩',conditional_after='仅当该路径缺本征态时，等待N10F06的相应产物')
task('N10F05','三个混合q的完整相干P像与交叉项',['N10F01','N10F03'],
 '三候选×两主副本×四档，最多24个候选q；另加独立控制',
 '按已锁Q和原始向量重构微观q，直接求Gq，并按每个源本征能量逐列筛选、相干累加Kq与等能Zq，构造Pq=Gq−Kq−Zq。保存各目标L的范数与交叉项；不能以候选平均Delta一次性分割，也不能用范数相减代替构造。等能/简并带及角权重沿用冻结规则。',
 'K/Z低能和等能目标确实完整才称完整P像，否则给明确缺项或界。报告||Gq||²、||Kq||²、||Zq||²、||Pq||²及<Gq,Kq>、<Gq,Zq>、<Kq,Zq>等；报告||Pq||²−||Kq||²−6Delta_bar和分L贡献。理论参照和独立控制偏差同时保留，不把控制均值重定义为共形代数。',
 'coherent_images_per_q.csv；cross_terms_per_q.csv；angular_shell_contributions.csv；independent_controls.csv；image_source_manifest.json',
 '优先直接对24个q作用，避免默认对每个240列窗口生产全量ns² Gram；若要复用，另存候选簇/控制小基上的H_(a,i;b,j)=<O_a v_i,O_b v_j>，尺寸2×2×m×m。当前G[2,2,ns]只有i=j，不能替代。',
 '3B：既有向量上的新matvec；提交前确认')
task('N10F06','仅在必要向量确实缺失时补本征窗口',['N10F02'],
 '只限依赖图判定无法用现有eig/targets/备份覆盖的N10块',
 '先排除可复用target、旧恢复白名单与已验备份。若仍缺完整低能窗或简并簇，按既定能量前沿连续求解，不能只挑想要的态。保持g和Hamiltonian冻结，并把新窗口所需KK/家族边成本一并预算。',
 '明确为何既有文件不足；给新增nev、能量前沿、完整簇、H/C2/正交/物理P及完整性验收。没有实际缺态证据就不触发本任务。',
 'conditional_ED_request.csv；new_window_checkpoints及数值验收；下游边请求',
 '最高成本的条件分支；本轮无可批准的统一nev/内存/时限。先给配置再经确认提交。',
 '4：可选的新ED分支',optional=True)
task('N10F07','新窗口完整家族分解与最终冲突分类',['N10F03','N10F04'],
 '在所声明完整的N10能窗内，三候选及其竞争父族/控制',
 '用冻结v0.5.0 descendant_span_v1 option B重建家族，接续冻结harden/resolve/S3/S4规则；逐态保留wP三档、总D、指定单父族、clean-P、conflict权重、父族rank、冲突来源、副本和窗口证据。旧数据先做相同流程回归；输入版本变化单列。',
 '原始态与投影模式分别裁定。没有冲突不等于primary；降低D权重或分离冲突方向不独立解决身份。物理P未知、路径不全或窗口不稳者不能升级。原始0.90和kappa阈值不变；不要求本任务把三候选变成严格P。',
 'raw_levels_final_by_window.csv；projected_modes_final.csv；family_spans.csv；conflict_evidence.csv；strict_primary_acceptance.csv',
 '矩阵齐全后主要在本机重分析，独立驱动复用冻结函数；不为运行整套CLI而重复无关OPE/全N生产。',
 '5：本地正式后处理')
task('N10F08','子空间收敛与独立物理证据综合',['N10F03','N10F05','N10F07'],
 '三候选簇及对应控制；固定N10逐窗比较',
 '将U用于真实跨窗Q重叠、主角、投影距离和尾部权重；结合能量相容性、完整相干P范数、保存窗口R_K和最终家族/冲突证据。全空间R_P=[D,P]−P若必要，需额外H(Pq)、G(Dq)等作用，明确另列成本，不把已有范数当完整分量代数。',
 '区分窗口收敛、生成元代数偏离和原始态持续混合；新增高能模式与原候选簇分别报告。没有控制支持的数值容差标拟议；不以刚好保住候选决定容差。稳定低权重仍是有效结论。',
 'subspace_convergence.csv；algebra_and_controls.csv；three_candidate_evidence_matrix.csv；remaining_uncertainties.txt',
 '主要本地小矩阵；全空间额外对易子作用为条件项，先独立申请，不默认包含在N10F05。',
 '6：综合验收')
task('N10F09','最终交付与图表使用裁定',['N10F08'],
 '本轮N10，不外推为N11/N12已通过',
 '报告严格raw P、稳定投影候选、后裔、稳定混合、窗口未收敛或证据不足，附每项来源与复现链。对图1只给符合现有门槛的点建议；投影组合如拟展示需单独符号和Delta_bar/sigma定义。更新台账，论文/Overleaf改动另按作者指令。',
 '当前四档已知三个目标raw权重失败的结论保留；完整D复核不能代替P权重门槛。新生成元构造如未来需要改进，须另版在独立控制上验收，不能本轮调到过线。',
 'N10_confirmation_report；图表可用结果清单；输入/代码/协议/输出SHA；台账',
 '本地交付；不自动提交N11/N12或改论文。',
 '7：交付')

d['todo'].extend(tasks)
d.setdefault('batch',[]).append(dict(id='P-N10-confirmation-20261031',ws='WK',kind='analysis',title='N10三类缺口的定向确认补算计划',date='2026-10-31',status='planned',
 summary='规划完整家族/最终冲突分类、跨窗微观U和完整相干P像；已有四档primary权重结论保留。尚未提交或运行本计划。',
 points=['先后处理/导出，后定向收缩，确缺态才ED。','直接q作用优先于全量源列四阶Gram。','L3/L4仅在依赖闭包需要时新增；已有target可复用但必须补齐必要outgoing。'],
 docs=[str(R/'后续补算清单_20261031.txt')],outputs=[str(R/'followup_plan')]))

notes=[
 ('范围与现状','本轮只规划N10 g=0.9437的rep14 L1、rep30 L2、rep55 L2及独立控制。新四档已实际计算primary权重，最大窗约0.872615、0.624181、0.586185，未过0.90。目标是完整解释投影方向、家族/冲突与近似共形结构，不以把原始态推过0.90为成功条件。'),
 ('已做，不重算','旧269行三档primary权重回归通过；14输出重跑逐字节一致；新四档128个原始payload与先前SHA一致。已导出O1/O2、G和源目标指纹，已保存Q及sigma_Delta；不重复求这些谱或把相同工作记作新功能。'),
 ('冻结项','保留Hamiltonian、每N协议（本轮N10 g=0.9437）、系数(-678.8481390009279,647.4376803695121)、alpha/E0完整精度、kappa_c=0.042169650342858224、三档kappa及0.90原始态规则。原始权重、投影mode dominant_weight、单父族权重、总D分别记录。'),
 ('新增输入的物理P前置','图1窗内原始态可由旧物理P锚绑定；新增高能源当前用KdagK对称传播，未作新PH测量。若用于完整严格分类，需要直接PH或经完整基底映射验收的P证据。该项与相位/Gram一起导出，不能误用source_parity或X。'),
 ('模块A：家族依赖','新输入仅7源块；s0_s0/s1_s1各L0/1/2，s0_s1 L1。L3在当前主要是target，不能自动充当完整KK源。先列所有实际父模、竞争家族和递推路径，再决定L3/L4及更高目标的必要性；旧完整N10导出和恢复文件可用但基底/规范未对齐不能拼接。'),
 ('模块B：跨窗重叠','对同一微观空间计算U=Va†Vb及端点Gram，存完整能量/量子数/列序/SHA。S0↔T2、T2↔W2、W1↔W2三个连接对照优先，旧基线↔S0作回归桥；只对候选依赖闭包涉及的块和完整简并簇操作。按共同低能候选簇比较主角，新增秩单列。'),
 ('模块C：相干全像','最小方案是直接对已保存的候选q作用，不要求全源空间的ns×ns Gram。q混合不同能量时按每源能量分割再相干求和，不能用Delta_bar分割。Pq=Gq−Kq−Zq中的K/Z须覆盖完整，交叉项保留。每列G[2,2,ns]没有i≠j信息。'),
 ('控制与理论参照','至少登记一个未参与标定的primary控制、两个非零K后裔控制，并尽量覆盖相近能区；最终数量和具体态由独立性及覆盖盘点确定。标定真空/流/s及后裔只用于重放。保留6Delta_bar理论残差与独立控制差异；控制中位数不改写共形代数。'),
 ('新求谱触发条件','只有依赖闭包需要的本征态在新target、旧恢复白名单和已验备份都不存在，或缺完整简并簇/必要前沿，才触发N10F06。不是因为没有下载到本机就新求谱；不是所有L3/L4都必须重做。'),
 ('验收与停止','输入SHA/基底不一致、回归失败、控制失效时停止相关链并排查。稳定低于0.90的混合、不确定的投影候选和生成元残差都可以作为结果，不反向调整门槛。没有独立依据的收敛容差标拟议，完成控制验收后记录协议日期和SHA；旧权重已经见过，不追称盲预注册。'),
 ('执行与授权','N10F00–02先本地盘点/诊断；N10F03微观U/P标签和N10F05相干像可共享向量载入并在配置审核后打包；N10F04只补依赖缺边，N10F06条件触发。最后本地完成N10F07–09。节点、核数、内存、时长、块、nev、输出根和验收依赖在盘点后一次性给出，由用户确认后才提交。不轮询、不删除集群原始数据；NAS读回校验前不得清理。'),
 ('记录方式','ledger.toml仍是唯一计划/状态数据源；本清单、CSV、HTML、MD由它生成，均不手改，不发布Artifact。该新增计划不改既有任务状态和论文，不把本计划写成已执行。')]
d['n10_confirmation_note']=[dict(title=t,body=b) for t,b in notes]

metas={tag:json.loads((R/'exports'/tag/'N10/meta.json').read_text(encoding='utf8')) for tag in ['S0','T2','W1','W2']}
oldp=Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/inputs/kk_export_20261021/export/N10/meta.json')
metas['OLD']=json.loads(oldp.read_text(encoding='utf8'))
estimates=[]
for aa,bb in [('OLD','S0'),('S0','T2'),('T2','W2'),('W1','W2')]:
 for key,b in metas[bb]['blocks'].items():
  if key not in metas[aa]['blocks']:continue
  a=metas[aa]['blocks'][key];na=len(a['energy']);nb=len(b['energy']);D=b['dim']
  estimates.append(dict(comparison=f'{aa}<->{bb}',block=key,n_a=na,n_b=nb,hilbert_dim=D,U_real_Float64_bytes=8*na*nb,
    two_vector_matrices_raw_bytes=8*D*(na+nb),note='只计U磁盘量及同时持有两向量矩阵的裸数据下界；不含Gram、序列化副本、基底/算符库、缓存、目标空间及新增L。'))
d['n10_overlap_budget']=estimates
d['meta']['updated']='2026-10-31（N10三类确认缺口的新计划已登记；未执行）'
out=[]
def simple(v):return not isinstance(v,dict) and not(isinstance(v,list) and v and isinstance(v[0],dict))
def emit(t,path=''):
 for k,v in t.items():
  if simple(v):out.append(k+' = '+json.dumps(v,ensure_ascii=False))
 for k,v in t.items():
  c=f'{path}.{k}' if path else k
  if isinstance(v,dict):out.extend(['','['+c+']']);emit(v,c)
  elif isinstance(v,list) and v and isinstance(v[0],dict):
   for z in v:out.extend(['','[['+c+']]']);emit(z,c)
emit(d);P.write_text('\n'.join(out).lstrip()+'\n',encoding='utf8')
assert tomllib.loads(P.read_text(encoding='utf8'))==d
print('Registered 10 planning tasks; no remote queries, computations, or submissions.')
