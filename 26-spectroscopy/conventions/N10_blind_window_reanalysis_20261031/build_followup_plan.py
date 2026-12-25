"""Derive follow-up plan from the existing ledger.toml, preserving its single-source role."""
from pathlib import Path
import csv,json,tomllib
R=Path(__file__).resolve().parent
d=tomllib.loads((R.parent/'supplement_plan_20261029/ledger.toml').read_text(encoding='utf8'))
ts=[x for x in d['todo'] if x['id'].startswith('N10F')]
assert len(ts)==10
by={x['id']:x for x in ts};done=set()
def visit(k,active):
 assert k not in active
 if k in done:return
 active.add(k)
 for x in by[k]['blocked_by']:assert x in by;visit(x,active)
 active.remove(k);done.add(k)
for k in by:visit(k,set())
O=R/'followup_plan';O.mkdir(exist_ok=True)
def write(name,rows):
 with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader()
  for x in rows:w.writerow({k:';'.join(v) if isinstance(v,list) else v for k,v in x.items()})
write('任务与依赖.csv',ts);write('跨窗U与向量内存下界.csv',d['n10_overlap_budget'])
lines=['N=10后续定向补算清单（2026-10-31）','范围：完整后裔/最终冲突、跨窗微观重叠、完整相干P像。','状态：仅计划；未提交作业，未修改论文/冻结代码。','唯一数据源：supplement_plan_20261029/ledger.toml。','']
for n in d['n10_confirmation_note']:lines += [n['title'],n['body'],'']
lines+=['='*75,'逐项任务']
for t in ts:lines += [t['id']+' '+t['title'],'前置：'+('、'.join(t['blocked_by']) or '无')+'；状态：'+t['status'],t['detail'],'']
lines+=['='*75,'最小源/目标请求原则',
 'rep14 L1候选：K目标L0/1/2；rep30/55 L2候选：K目标L1/2/3。',
 'L3若作为KK源：L2/3/4；L4若作为KK源：L3/4/5。仅作为target或家族中间态不自动认证自身primary。',
 '先验证已存targets是否足以复用，再补outgoing；保存窗口逆向矩阵可按已验共轭关系获得时，仍不得伪造该源的完整像Gram。',
 '', '跨窗导出数据量（当前7源块，实Float64）']
for pair in ['OLD<->S0','S0<->T2','T2<->W2','W1<->W2']:
 a=[x for x in d['n10_overlap_budget'] if x['comparison']==pair]
 lines.append(f"{pair}：只U约{sum(x['U_real_Float64_bytes'] for x in a)/1e6:.3f}MB；最大单块两矩阵裸内存下界约{max(x['two_vector_matrices_raw_bytes'] for x in a)/2**30:.3f}GiB。")
lines+=['这些不是提交预算：没有计入目标空间、Gram、元数据、序列化临时副本、基底和算符库；形成U仍需读取微观向量和做矩阵乘法。新增L3/L4在依赖盘点后另加。',
 '', '相干P像的最小工作量',
 '候选最多为3方向×2主副本×4档=24个q，控制另计。先对这些q直接作用；若需要可重用交叉Gram，仅在候选簇/控制小基上保存2×2×m×m，不默认扩为每个240源列的全量四阶Gram。',
 '完整R_P若需要D_tPq及PD_sq，必须另计H(Pq)、G(Dq)等作用；范数恒等式不是完整分量代数检验。',
 '', '建议打包顺序',
 '第一包：本地N10F00/01/02，给出实际缺项与资源配置。',
 '第二包：经确认后，在已有向量上完成N10F03+N10F05，尽量共享加载和物理P验收。',
 '第三包：依赖闭包所需的N10F04；只有确缺本征态时插入N10F06。',
 '第四包：本地N10F07/08/09。最终P/D流程与代数证据分别报告。',
 '', '提交前须一次性交付：',
 'N/g、代码与输入SHA、每块源/目标E及Delta前沿、完整簇、原有/新增nev、物理P/相位来源、全部必要边、Q/控制列表、原始向量大小、峰值RAM测量、核数/节点/墙钟依据、重启粒度、输出根、验收依赖和并发写入检查。',
 '本轮没有可批准的统一nev、核数、内存或时长；数值未知处留待盘点，不编造。提交须用户确认，提交后不轮询，原始数据不删除。']
(R/'后续补算清单_20261031.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8-sig')
qa=dict(plan_only=True,tasks=10,dependency_graph='PASS',new_jobs_submitted=0,conditional_new_ED=True,source_of_truth=str(R.parent/'supplement_plan_20261029/ledger.toml'))
(O/'PLAN_QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
print(json.dumps(qa,ensure_ascii=False))
