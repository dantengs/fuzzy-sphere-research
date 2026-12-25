"""Write the local, timestamped Chinese audit from the latest offline analysis."""
from analysis import *
roles={'pair':'真空与 s','current':'J','stress':'T'}
def pct(x):return f'{x*100:.1f}%'
def fmt(x):return '—' if x is None else f'{x:.3g}'
def total(rr,k):return sum(r[k] for r in rr)
def usage(rr):return pct(total(rr,'cpu_h')/total(rr,'core_h'))
def m(r):
 a=r['cap_measured'];b=r['cap_latest']
 return str(a) if a==b else f'{a} → {b}'
out=[f"""# SO(5) 模糊球 N=16 的 DMRG 进度和效率核查

集群时间 {d['at']}。检查目录 `/nfs/work/researcher/dqcp_dmrg/v0.4.0/cal1416-1224-b`，版本 `{d['revision']}`。只读检查作业、计时、检查点元数据和轮次测量。没有提交、暂停或改动任务。N=16 的九个作业均从冷启动开始，N=14 的三个加密作业另计。

## 进度与资源

N=16 有 {len(active)} 路在跑，{sum(r['state']=='unresolved' for r in nums)} 路正常退出但未通过物理验收，{sum(r['state']=='finish' for r in nums)} 路通过。全部累计分配约 {total(nums,'core_h'):.1f} 物理核时，CPU 累计约 {total(nums,'cpu_h'):.1f} 小时，平均占用率 {usage(nums)}。在跑的作业合计申请 {total(active,'cores')} 个物理核，{total(active,'mem_req_GiB')} GiB，驻留内存合计约 {total(active,'rss_GiB'):.1f} GiB。

| 作业 | g | 通道 | 状态 | 单向扫数 | 已测 M → 当前档 | ⟨L²⟩ | 相邻往返能量差 | 小时 | CPU 占用率 | 峰值 GiB |
|---|---|---|---|---:|---|---|---:|---:|---:|---:|"""]
for r in nums:
 l=' / '.join(f'{x:.5f}' for x in r['L2'])
 out.append(f"| {r['job']} | {r['g']} | {roles[r['role']]} | {r['state']} | {r['sweeps']} | {m(r)} | {l} | {fmt(r['drift'])} | {r['wall_h']:.2f} | {pct(r['util'])} | {r['peak_GiB']:.1f} |")
out.append("""
只统计已有往返测量的扫数，往返一次计两扫。首次换档没有同档能量差。Slurm 的每作业 64 个逻辑 CPU 对应绑核日志的 32 个物理核，禁用同核双线程。结束作业取计时文件的经过时间、CPU 秒和峰值 RSS，在跑作业取 squeue 和单任务 sstat 的 AveCPU、AveRSS、MaxRSS。两种内存统计覆盖范围略有差异。占用率为 CPU 时间 /（经过时间 × 32），反映忙闲程度。采样值有延迟，不等于浮点效率。

按 launch/campaign.py 的 decide 与 labels，在最终档同档相邻两次往返的去惩罚能量变化须 ≤ 5×10⁻⁵，双根取较大值。空间总角动量平方 L² 和内部 SO(5) 二次 Casimir 算符 C₂ 的期望值与目标均须相差 < 0.01。真空和 s 的目标为 (0,0)，J 为 (2,3)，T 为 (6,0)。局部求解残差、截断和物理验收分别检查。当前没有可用于提取 Δs 或反推临界耦合的完整 N=16 点。

## 与 Chen 等的 PRL 132, 246503 对照

[正文第 3 页](https://arxiv.org/pdf/2307.05307#page=3) 使用 QSpace，显式保留 SU(2) 自旋、电荷和轨道角动量投影两项 U(1)。最多 4096 个 SU(2) 多重态，作者约合 12000 个 U(1) 态，截断误差控制在 5×10⁻⁵ 内。[补充材料式 S24](https://arxiv.org/pdf/2307.05307#page=11) 把每轨道两谷拆成相邻的两个四维站点。论文的 N=16 指所研究体系的最大规模，未给出同一耦合、四个目标态、同一验收条件的用时和内存。无法由此计算相对加速比。

我们的双根同时优化真空和最低标量单态 s，使用 Spin(5) 约化，16 个十六维站点，辅助哈密顿量 H+8L²，名义键维 1800、3000、4500。局部搜索额外扩展 1600 个方向。守恒流 J 和应力张量 T 用 block2 0.5.4，SU(2)A × SU(2)B，32 个四维站点，辅助哈密顿量依次为 H、H+8C₂。两套实现也保留电荷和角动量投影。J、T 名义键维依次为 1000、2000、4000、8000、12000。KeepOne 为对称性分块保留至少一个方向，实际键维可超过设定值。物理测量均用原始 H。

| 作业 | 通道 | 最近检查点中心键多重态 | 展开态数 | 全链最大多重态数 | 最近测量往返的截断指标 |
|---|---|---:|---:|---:|---|
""".rstrip('\n'))
for r in nums:
 a=dim[r['job']]
 loss=('真空 '+fmt(r['loss0'])+'，s '+fmt(r['lossS'])+'，等权 '+fmt(r['loss_mixed'])) if r['role']=='pair' else 'DW '+fmt(r['DW'])
 out.append(f"| {r['job']} | {roles[r['role']]} | {a['middle_reduced']} | {a['middle_expanded']} | {a['max_reduced']} | {loss} |")
out.append("""
中心键取 8 个轨道对 8 个轨道。双根取 state.npz 中间帧列数，Spin(5) 表示 (a,b) 每列乘 (a−b+1)(b+1)(a+2)(a+b+3)/6。J、T 取 F.MPS.INFO.KET.RIGHT.16 中各分块重数，乘 (2S_A+1)(2S_B+1)，并与反向扫中心 Mmps 交叉核对。展开态数只用于理解对称性压缩。它既不能换算实际算量，也不衡量小权重方向有多少物理贡献。

双根统计末次测量往返每个截断位置上投影损失的平方范数，分别给最大值和逐键等权平均后的最大值。block2 的 DW 取末次测量往返两个方向的最大丢弃权重。论文未给出同口径的逐键记录。这些量与相邻往返能量差、能隙精度和量子数污染没有一一对应关系。

## 性能和下一步

| 通道 | 累计物理核时 | CPU 小时 | 占用率 | 最终档已测单向扫数 | 单扫中位分钟 | 局部本征求解 | 中段耗时占比中位数 | 其余关注项 |
|---|---:|---:|---:|---:|---:|---:|---:|---|""")
for role,lab in roles.items():
 rr=[r for r in nums if r['role']==role]
 a=[r for r in times if r['N']==16 and r['role']==role and r['cap']==(4500 if role=='pair' else 12000)]
 def frac(k):return pct(total(a,k)/total(a,'wall_s'))
 def med(k):return statistics.median(t[k] for t in a)
 other='环境与扩展 '+frac('env_s') if role=='pair' else f"读写 {frac('rw_s')}，每扫 Ndav 合计中位数 {med('ndav'):.0f}"
 out.append(f"| {lab} | {total(rr,'core_h'):.1f} | {total(rr,'cpu_h'):.1f} | {usage(rr)} | {len(a)} | {med('wall_s')/60:.1f} | {frac('eigensolve_s')} | {pct(med('center_fraction'))} | {other} |")
out.append(f"""
核时覆盖启动以来所有档位。单扫计时与环节占比只覆盖完成往返测量的最高档，未计独立测量、检查点和在途扫。双根中段取中间 5/15 个切口，J 和 T 取中间 9/31 个切口，占比按局部更新耗时统计。Ndav 是求解器逐位置报告的 Davidson 计数。双根的 env 包括路径布局、搜索空间扩展和环境张量构建，不能单独归因到某一种收缩。

1. 首先解决角动量偏差。g=1.156 下 J 的 ⟨L²⟩ 从 M=8000 的 2.09923 变为 M=12000 的 2.05141，后两个往返依次为 2.05104、2.05104。s 在 M=4500 最后五个往返为 0.02007、0.02006、0.02009、0.02013、0.02018。建议在以后获准续算时优先对未过关的通道利用原检查点做升档对照，检查根序、L²、C₂、物理能隙及跨档漂移。旧态只作起始猜测。不能据此断定某一新键维必将通过。
2. T 的主要耗时集中在局部本征迭代。冷启动选态的代价还需对照试验。g=1.165 在 M=12000 的前三个往返 ⟨L²⟩ 从 12.40 降至 6.57 再到 6.078。优先改善初态，已有同 N 合格种子后可做近邻耦合延续并用独立冷启动复核。保留判据，监测错根及随耦合变化的态重叠。不要把同一个未验收态推广到所有点。
3. 双根可先拆分中间切口的环境构建与扩展计时，检查批量收缩、负载不均、重复构造和线程同步。后续可比较 8、16、32 核下通过验收所需的墙钟时间及核时。J、T 比较 Davidson 初猜和预条件，结合各分块实际权重评估 KeepOne 的成本。未经对照不删除量子数扇区。优先级低于以上项目的是单纯加快读写。

对照用的 N=14 加密点采用已验收父态，三路均通过。g={vs[44827]['rows'][-1]['g']} 处取 J 定标，即 ΔX=2(E_X−E₀)/(E_J−E₀)，有 Δs={2*(es-e0)/(ej-e0):.8f}、ΔT−3={2*(et-e0)/(ej-e0)-3:.8g}。[此前同 g 数据](../../ising_transfer/DMRG_checks.csv) 的 Δs 约 2.811523。升档位移约 −0.000220，提醒我们同档能量稳定不能作为绝对精度担保。N=14 未计入以上 N=16 资源。

## 复核

- [逐作业数据](jobs.csv)、[测量历史](history.csv)、[单向扫计时](timing.csv)、[键维统计](dimensions.csv)。
- [原始记录快照]({snap.name})、[检查点头信息]({snap.name.replace('snap','headers')})。已核对 COMPLETE 和 manifest 摘要、作业身份、双根中心列数及 block2 中心元数据校验和，未下载完整波函数。快照中的 sources 保存冻结实现文件摘要。
- [采集脚本](snapshot.py)只读远端。已有配套快照时，顺序运行 dimensions.py 和 note.py 可在本地重建表格和本页，后者调用 analysis.py。归档校验和随快照更新时须另行维护。""")
Path('README.md').write_text('\n'.join(out)+'\n',encoding='utf8')
