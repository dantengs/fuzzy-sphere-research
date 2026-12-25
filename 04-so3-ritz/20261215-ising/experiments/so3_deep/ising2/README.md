# Ising v2 预运行约定与复查

在真实计算前固定[独立方案](plan.md)及下列实现细节。每个尺寸 n = 4 到 8 分开运行三个生产任务。每个任务只使用一个 CPU，保留独立封存。没有一个生产任务能访问另外两个的文件。对照端的精确对角化与全和共用参考哈密顿量构造。MC 端用独立构造。比较进程在三个产品都已锁定后从蒙卡块求谱，独立重放，同步删除统计块。比较后的附加检验用新的角动量算符与惩罚项直接选根，不能视为第三种独立的相互作用实现。

* 计算节点要求 x86 长双精度有 64 位有效数字、Haswell 单线程 OpenBLAS。联合流种子、尺寸、双占层、统计块和测量分流编号按方案排列，先两种子各 128 块，再合并。每层每块每流 262144 次。六组行质量先按深度再按偶标量、奇标量、偶张量顺序混合。累积分布取最近偶整数点。只用实际概率加权。两条路径分别校验整数计数及全部 G、A、V 块均值。
* [最初的物理意见](../../../../../24-mc-development/so3-ritz/experiments/so3_deep/ising2/reviews/num_pre.md)、[统计意见](../../../../../24-mc-development/so3-ritz/experiments/so3_deep/ising2/reviews/audit_pre.md)与[流程意见](../../../../../24-mc-development/so3-ritz/experiments/so3_deep/ising2/reviews/ops_pre.md)保留所有阻断项。原有密集湮灭算符和两粒子旁观轨道张量已改用稀疏矩阵，固定 M 空间最终的 H、L²、X 仍显式存储。独立参考沿用完整对角化，其他路径只对角化对称性算符和窄子空间。
* QR 的相对秩统一按 R 对角元的绝对值与其中最大值之比判断。传播过的所有正交块组成的矩阵单独按奇异值比严格大于 1e−9 报秩，历史只进入诊断。每步保留宽度为 3、2、2。完整空间成本、对称性扇区大小、各次实际秩和饱和均须披露。
* [解析支撑检查](../../../../../24-mc-development/so3-ritz/experiments/so3_deep/ising2/reviews/support.md)在确定提议概率前排除严格不可能的行。用二项式相似变换、角动量投影多项式和互素模数判断精确零，反向相似变换独立复查。只修正提议行质量，不删除抽样格、试探列或观测贡献。没有使用能谱信息。
* 严格验收完整沿用原方案。确定性变分与单调性直接用浮点不等式判断。单列两数之差和浮点末位间距，在 2e−9(2+|a|+|b|) 范围内标记为接近复核分辨率。除非另有严格证明，仍判为未解决，不借此豁免任何失败。数值检查通过只表明重放成功。主结果、诊断、两次重复和全部删组保留。尺寸级验收要求全部指标通过，前进到其他模型至少要同时满足两个新尺寸通过，且本轮依用户要求只做 Ising。
* 封存的汇总清单先经独立审查。发布时从作业凭据核对每个产品，再按摘要逐项独立复核导出表和各尺寸判定。若审查失败，保留失败证据，不允许按物理读数改参数或换样本。

## 发布后复核

仅在获准查看这一轮已披露结果时使用以下命令。它们核对发布回执（原路径 `benchmark2.json`），不重新抽样。

~~~powershell
python -I -B -S experiments/so3_deep/ising2/verify_table.py committed 377a8dd94d516520ab40f8a790ef962425e434c40b53736dc18c898355aff3c5
python -I -B -S experiments/so3_deep/ising2/margins.py
python -I -B -S experiments/so3_deep/study/ising2_report.py
~~~

[比较作业的审查](../../../../../24-mc-development/so3-ritz/experiments/so3_deep/ising2/reviews/ib_check1.md)、[表格审查](../../../../../24-mc-development/so3-ritz/experiments/so3_deep/ising2/reviews/table.md)和变分及传播不等式（原路径 `inequalities.md`）分别记录凭据、判定逻辑和精确算术的适用范围。工作树内的 `scratch/so3_ising2/Ising-MC-ED.html` 展示全部尺寸和预警，`benchmark2/comparison.csv` 与 `benchmark2/margins.csv` 给出逐行对照与带符号不等式。完整删组和联合协方差在 `benchmark2/Ising-MC-ED.zip` 的 `raw/ibverify.json` 中。严禁将任何已发布的数值作为求解输入。
