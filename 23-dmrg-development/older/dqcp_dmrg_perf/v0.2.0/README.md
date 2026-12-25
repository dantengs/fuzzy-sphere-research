# SO(5) DQCP DMRG

从 [组件库](docs/components/README.md) 查模型、对称性、求解器、检查点、验证和调度接口。v0.3.0 继续使用本源码目录。单根入口仍为 `fsdmrg.run`，双根入口为 [fsdmrg.paired](fsdmrg/paired.py)。

双根计算在真空与标量 S 之间共享截断基底，流 J 单独求解。用三个物理能量计算 Δs = 2(Es−E0)/(EJ−E0)。参见 [盲测协议](scripts/blind_protocol.md) 和 [提交及校验记录](results_cluster/v0.3.0/trials.tsv)。作业号依次对应双根、J、双根续算、J 续算、FuzzifiED 和揭盲。

首次 N=5 失败保留在 N05-01（原附件 N05-01.json）。同点开关对照（原附件 diagnostic-N05） 只供诊断。修复后使用新种子，固定验证耦合 g=0.957361。表中均为 DMRG 连续运行的物理能量，参考值仅用于验收。

| 轨道数与记录 | E0 | Es | EJ | Δs |
| --- | ---: | ---: | ---: | ---: |
| N=4（原附件 N04-03.json） | 4.031888050 | 11.512247101 | 8.859165816 | 3.099203905 |
| N=5（原附件 N05-02.json） | 5.498983294 | 12.187570307 | 9.932510369 | 3.017275816 |
| N=6（原附件 N06-01.json） | 6.978675441 | 13.067556095 | 11.093550010 | 2.959448971 |
| N=7（原附件 N07-01.json） | 8.465477521 | 14.083737897 | 12.318118012 | 2.916576509 |

这里的 Δs 从 N=6 起低于 3。验证耦合未按临界点选取。临界轨迹和热力学极限仍待独立研究。

集群目录为 `/work/example/dqcp_dmrg/v0.3.0/<试验编号>`。每项试验保留配置、提交号、封印、Slurm 输出及检查点。未揭盲时只读外层状态和收据。结果中的 `prediction` 是连续求解，`restart` 是独立续算，`reference` 是 FuzzifiED 对照。峰值 `peak_kib` 按进程统计，包含最终测量。

| 工程检查 | research-cluster 作业 | 结论 |
| --- | --- | --- |
| N04-01 | 43391–43394 | 计算节点缺少 GNU time，求解未启动。改用标准库计时后另行冻结 |
| dev-N04-keep、dev-N05-keep | 43407–43412 | 用已揭盲数据检验保留量子数块的作用，不能算新盲样 |
| dev-sparse-ref、dev-sparse-ref02 | 43431–43435 | 小块与简并子空间出现非正交向量，保留失败及诊断记录 |
| dev-sparse-ref03 | 43436–43438 | 稀疏与稠密参考经 N=4–6 分别复核。满秩非正交子空间用实测重叠矩阵重对角化 |
| dev-config-join | 43439 | 三个尺寸各三个扇区，半串匹配生成的基矢及次序与原枚举完全一致 |
| dev-replay | 43446–43461 | 已揭盲检查点复测（原附件 replay.jsonl）逐项比较稀疏矩阵与直接作用的核验开销 |

## 历史版本 v0.1.0 的对角 SU(2) 方案

四味 SO(5) DQCP fuzzy-sphere 模型的新版 DMRG。和 v0.0.1（ITensor，4 个 U(1)，每个费米子模一个站点）完全独立：纯 Python 实现，核心是 block2 0.5.4。模型约定逐项照抄 FuzzifiED 1.3.0（与 v0.0.1、Tcc 相同）。

## 设计

| 项目 | 做法 |
| --- | --- |
| 站点 | 空间轨道 p=2(m−1)+段，段 A=(1,3)、B=(2,4)，共 2N 个站点，每站点为 d=4 的 SU(2) 局域空间 |
| 自旋 | ↑={1,2}，↓={3,4}，即 SU(2)_A×SU(2)_B 的对角子群 |
| 守恒量 | 粒子数、总自旋 S（非 Abelian）、2Lz |
| 哈密顿量 | `fsdmrg/model.py` 构造自旋轨道算符，`spinfree.py` 抽出自旋无关积分 h、g，并做往返门槛（≤1e-12，同时证明 SU(2) 不变） |
| MPO | block2 FastBipartite，二体项按 block2 量子化学约定 `((C+(C+D)0)1+D)0` 输入 |
| Lz | block2 自带的 SAnySU2LZ 模式对本模型给出错误能量（即使 orb_sym 全为 0，一体随机测试也错）；改用通用自定义哈密顿量，加入可加的 "U1" 群，并覆写两个量子数钩子（`block2_ham.py`） |
| S 初态 | 由真空 MPS 加 0.3×随机态拟合得到，保留对真空的投影（`S_init`，默认 vacuum） |
| 扇区补种 | Lz 扇区很多，小 χ 阶段截掉的扇区无法被噪声恢复（N=6 真空卡在比 ED 高 1.4e-4 处）。每次增大 χ 前，把 ε·随机 MPS 拟合叠加进去（`reinject_eps`，默认 1e-3） |

## 目标态（`fsdmrg/targets.py`）

| 目标 | 2S | 2Lz | 辅助项 |
| --- | --- | --- | --- |
| vacuum | 0 | 0 | 无 |
| V | 2 | 0 | 无（最低 S=1 态） |
| T14 | 4 | 0 | 无（最低 S=2 态） |
| S | 0 | 0 | λ_L L² + λ_C C2，并对真空做投影 |
| current | 2 | 2 | μ S_B²（排除 ∂V） |
| stress | 0 | 4 | λ_C C2（排除 ∂²V） |

## 已完成的验证（云端 2 核）

- 往返门槛：N=3–6 的 H、L²、C2、S_B² 误差 ≤3.3e-16。
- 独立 Fock ED：N=6 的 vacuum、V、T14 与 Tcc ED 相差 ≤2.3e-14；C2 取整数 0、2、5。
- block2 N=4：六个目标与 ED 相差 ≤1e-10。
- block2 N=6：最终 M=800 个 SU(2) 多重态。六个目标全部算完约 2 分钟。
  - 能量误差：S 为 4.8e-7，vacuum 为 3.2e-8，其余 ≤5e-12。
  - 双标定维数对 Tcc ED 的最大误差为 2.5e-7（要求是 1e-4）。
  - 对照 v0.0.1：要 χ=2048 个 U(1) 态、数小时才达到同等精度。
- N=8 真空：M=1500 时误差 2.5e-4，约 4 分钟。对照 v0.0.1：χ=3072 时误差 1.6e-3，约 2 小时。
- **N=8 六个目标全部完成**（10-22，集群，M=4000，每个目标 64 核）：能量误差 2.2e-6 至 6.1e-5，双标定维数对 Tcc ED 的最大误差 2.6e-5。详见 `docs/v010_build_record_zh.md` 第 4.7 节。

## 使用

```bash
pip install block2==0.5.4 numpy scipy          # 集群离线安装见 scripts/setup_env.sh
python tests/test_small.py                       # 门槛 + ED + block2 N=4
python -m fsdmrg.run configs/test_N6.toml vacuum # 每个进程算一个目标；S 需要先算 vacuum
python -m fsdmrg.summarize OUT_DIR references/N6.toml
sbatch scripts/run_target.sbatch configs/N16_epyc9755.toml vacuum
```

结果写在 `OUT/<目标>/results.json`，每个阶段完成后原子重写。积分和门槛报告在 `OUT/integrals.npz` 与 `integrals_report.json`。
续算：保留 scratch 目录，重新运行同一命令即可，已完成的 χ 阶段会跳过。

## 限制

- 截断误差外推（`extrapolation`）只作诊断。各阶段若没有在各自的 χ 下收敛，外推不可靠，N=6 中 S 的外推偏差达到 6e-4。
- 只利用了对角 SU(2)。同时守恒 SU(2)_A×SU(2)_B 还需要自定义群，留待下一步。
- 没有测 H 方差；态的身份由 C2、L²、S_B² 期望值和投影重叠来检查。
