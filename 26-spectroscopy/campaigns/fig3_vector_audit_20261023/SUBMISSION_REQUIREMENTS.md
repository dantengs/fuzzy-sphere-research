# 待用户提交的补算任务合同

本文件是待提交的物理输入/输出要求；本轮没有提交作业。逐点动作和资源以主报告及 POINT_ACTIONS.csv、BATCH_PLAN.csv 为准。

## 只计算必要量

固定现有点的 N 和实际 g，不再调优，不新增 current、stress 或全谱任务。ground 目标为 L=0、SO(5) C2=0 最低态；phi 为 L=0、C2=2、PH P=− 的最低矢量态。交换对称性 X 与 PH 宇称 P 分开保存。

定义物理算符 Q_i=Σ_m c†_m Γ_i c_m，m_i=Q_i/N_orb。直接输出：

- 原始复数/实数 `<phi_i|Q_i|0>` 与绝对值，及除以 N 后的 A_phi=|<phi_i|m_i|0>|；相位规范随原态记录，不用相位未定的符号作物理结论。
- `<0|m_i|0>`、`m2_component=||m_i|0>||²`，以及 SO(5) 总二阶矩。只有基态已验为 singlet、分量规范和各向同性已核对时，才用5乘单分量代替显式总和。
- 不先除 OPE 的 Z_phi；不只保存最终归一化系数；不使用截断激发谱求和代替上述完整向量范数。

只存 ground 的点可以先做 m²，Fig3c 的这一分支不必等待 phi 求解。A_phi 才需要两态。

## 优先使用对角算符路径

在已核对的 A/B 分段规范中 Q=Ne_A−Ne_B。按匹配的 CompSpace sector offsets 对 ground 加权后，与 phi 做点积或直接求范数，可以避开完整 H、C2、CompOperator 和密集 SegSpace.sts 的加载。

此路线使用前要导出/核对：vector ordering fingerprint、sector 起止、Ne_A/Ne_B、full/X-reduced/PH-reduced 表示、交换展开映射及规范相位。约化向量不能直接套用未经核对的全空间 sector 范围。先在本机已验的 N6/N8、g=.9 点上与原生 Gamma2 rank0 算符做一次数值回归，再批处理。

若采用原生密度角模式，明确 r²=N 与球谐规范。已读源码给出 m=√(4π)·gamma2_rank0；新任务应直接按 Q/N 定义输出并留下回归证据，从而消除历史归一化来源的缺口。

## 缓存复用规则

- 两态均在同一完整 eig window 中时，优先从同一 window 取 ground/phi，避免跨 producer 拼接。
- 持有 ground 的旧调优缓存时，只补 phi；先恢复或重建该版本匹配的基底。缺基底不等同于 ground 向量丢失。
- `index.jls`、能量数组、SHA sidecar、KK 小空间系数和旧报告不等同于物理向量本身；索引所指 payload/外部向量也必须当前存在。
- 极接近的浮点 g 别名（1–2ulp）保留原始 g，不伪装成 bit-identical；可在目标 g 上做残差复验或显式残差上界检查，不因文本末位不同自动重求整态。
- payload 存在但未实际解码/校验的条目，先做计算节点加载预检；没有失败证据时不默认重复求态。大文件不在登录节点反序列化。

## 每点必须保存的输出

1. N、nf=4、Ne=2N、g 的十进制与 Float64 hex/bitstring；source run、Julia/package/operator版本和内容 SHA。
2. basis/ordering fingerprint，selected ground/phi 的准确 stateID、列号、路径、向量SHA、表示方式和展开映射。
3. 原始能量、H残差、C2期望/残差、范数、PH与X标签及验证范围；不能仅靠最低能排序命名phi。
4. Q/N 的定义及分量、裸矩阵元、A_phi、m2_component、m2_SO5sum、`<m_i>`；是否使用各向同性因子5。
5. setup、读取/校验、补求态、收缩、写出各阶段的 walltime/CPUtime/峰值内存，以及每点成功状态。
6. 新求得的两态向量与小型 sector metadata 要持久保存，不能仅留下能量索引而再次丢失向量。

## Fig3c 的首批共同耦合

现有 N5–9 调优点共同覆盖 g=.885、.895、.900、.905，共20个点。优先补这20点的 m² 和 A_phi，在固定 g 下比较多 N；随后拟合时保留窗口和有限尺寸修正敏感性。不同 N 的最终 g*(N) 不能并为固定 g FSS。

这组只是参考耦合附近的局部数据，不能覆盖原文0–2的整个相图区间。是否另扩宽g网格留给用户后续决定，不混入本轮已有点补算清单。
