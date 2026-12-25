# SO(5) 味道压缩实测：单态/矢量表示计数（2026-09-16）

测量方法：`prepare_exact_l` 装配 C2 后稠密对角化，按本征值计数
（C2(p,q)=(p(p+3)+q(q+1))/2：单态=0，spinor=1，vector=2，adjoint=3，(2,0)=5）。
脚本：`experiments/measure_so5_singlets.jl`；本地 Julia 1.11.7，8 线程。

| N | 扇区 | exact-L 维数 | 目标表示维数 | 压缩因子 |
|---|---|---|---|---|
| 6 | 中性 L=0 (q1=0,q2=0,p=0) | 284 | 单态 22 | 12.9× |
| 6 | 带电 L=0 (q1=1,p=1) | 189 | vector 21 | 9.0× |
| 7 | 中性 | 1,456 | 单态 45 | 32.4× |
| 7 | 带电 | 1,251 | vector 89 | 14.1× |
| 8 | 中性 | 10,442 | 单态 209 | **50.0×** |
| 8 | 带电 | 8,285 | vector 371 | 22.3× |

要点：

1. **压缩因子随 N 增长**（中性 12.9×→32.4×→50.0×）。保守外推 N=10 中性
   L=0 的 619,436 维 → 单态约 3,000–6,000；H 存储从 31.7 GB 降到 <1 GB。
   N=11 标量扇区随之从"1.5 TB 节点的边界任务"变为常规任务。
2. 带电扇区同样受益（N=8 22.3×，vector OPE 只需 (1,0) 表示本身）。
3. spinor 计数为 0（Ne=N 偶数费米子宇称下不出现半整数味道表示，符合预期）。
4. 物理依据：`model_terms` 的 density/gradient/field 三项均为 SO(5) 味道
   单态（field=n₆，第 6 味不参与 SO(5)），全部耦合值下对称性精确成立。
5. 现状冗余：(q1,q2)=(0,0) 零权空间混有所有含零权表示的零权态
   （N=8 中性：209 单态 + 251 vector零权 + 810 adjoint零权 + 956 (2,0)零权 + …），
   对标量谱是纯重复。

含义：SO(5) 味道最高权投影是比 lazy action 更大的杠杆，且两者乘法叠加；
lazy 内核应在压缩基底上设计，避免返工。

## 实现与验证（2026-09-16，Phase 1a 完成）

实现：`models/O5Vector/src/flavor_hw.jl`。

- 根算符数值推导：10 个厄米生成元 G_ab = -i U†(Eab-Eba)U 张成 so(5)，
  在其上对 ad_Q1/ad_Q2 联合对角化得到 8 个根矩阵；正根 (1,0),(0,1),(1,1),(1,-1)
  的单体 Fock 算符经 GetDensityObs 的 l=0 分量装配。根矩阵满足
  [Qi,R]=αi R（检验到 1e-12），映射严格落在目标权空间。
- 单态/vector HW 子空间 = C2 在对应 Casimir（0 / 2）的本征子空间
  （B2 Casimir 无简并碰撞），与升算符零空间互为独立构造。
- API：`flavour_raising_map`、`flavour_hw_isometry`、`prepare_flavour_hw`、
  `flavour_hw_transition`；测试 `test/flavor_hw.jl`（74 项）。

验证（N=4–8，中性+带电，全部 PASS）：

1. 两种独立构造的子空间维数一致（E 零空间维数 == C2 本征子空间维数），
   N=8 中性 209、带电 371，与 C2 计数测量吻合；
2. ||E·W|| ≤ 1.4e-14（真单态被真升算符湮灭）；W†W=I 到 1e-13；
3. 压缩后 H(θ) 谱逐本征值包含于全扇区谱，最大偏差 8e-14（N=6 中性），
   其余 ≤ 8e-15；
4. **W 为稠密矩阵**（非零元 43–69%）：N=10 中性扇区 W ≈ 619,436×~4,000
   ≈ 20–40 GB，epyc 可承受；N=11 起稠密 W 不可行，需迭代投影或
   味道适配基底（Phase 1b 决策点）。

## 集群战役（2026-09-16，Phase 1b/2 联合验收）

部署：`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/compressed_20260916`
（kimi 分支 8aa5766，depot 复用 round3_dev_20260916）。驱动 `experiments/compressed_sector.jl`。

| 作业 | ID | 节点 | 内容 |
|---|---|---|---|
| n9_check | 2438 | example-node-1536-0 | N=9 中性+带电：迭代 W vs 稠密 W 对照 + 子空间 ED |
| n10_scalar | 2439 | example-node-384-3 | **根治层验收**：N=10 中性 L=0 压缩流程在 376 GiB 节点完成（arena 装配 + 迭代 W + 子空间 ED），不需 1.5 TB 节点 |
| sweet_spot_o5 | 2440 | example-node-384-4 | 甜区重测：arena 后 O5 N=8 在 1/8/16/32/64/128/256 核的 scaling（对照基线 old_ref） |

集群 N=6 冒烟已通过：能量与本地一致到 1e-15，迭代/稠密子空间误差 2.2e-16。
结果目录：`results/compressed_20260916/`。
