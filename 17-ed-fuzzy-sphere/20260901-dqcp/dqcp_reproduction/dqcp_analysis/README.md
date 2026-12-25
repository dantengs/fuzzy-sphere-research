# SO(5) DQCP：低 N 校验、完整谱与 OPE 提取管线

## FFK-informed SO(5) spectrum/OPE atlas

`build_so5_ffk_atlas.py` reorganizes the existing SO(5) DQCP spectra and OPE
results using exact symmetry channels, Table-VI conformal-family transfers,
integer tower residuals, and an explicit DQCP `K^dagger K` retest queue.  It
does **not** reuse generator coefficients from the separate six-flavour O(5)
vector model and does not promote raw matrix elements to OPE coefficients.

```powershell
python -B dqcp_reproduction/dqcp_analysis/build_so5_ffk_atlas.py
```

The outputs are under `results/so5_ffk_atlas/`; the interpretation and model
boundary are documented in `../docs/so5_ffk_reclassification_20260901.md`.

本目录把三个容易混淆的对象分开：

1. 四 flavour 的 SO(5) DQCP fuzzy-sphere Hamiltonian；
2. 六 flavour 的 O(5) Wilson–Fisher fuzzy-sphere Hamiltonian；
3. `vst` mixed-correlator bootstrap 的 EFM 谱和 OPE 向量。

这里的代码只处理第 1 项，并把结果与第 3 项比较。`../o5_run/` 中的
O(5) Wilson–Fisher 数值不能直接作为 DQCP 数据。

## 计算顺序

### A. Ising 低 N 基准

`ising_low_n_check.jl` 从 FuzzifiED 官方 `ising_ope.jl` 扩展而来。它按论文
Supplement Eqs. S25、S28–S37 输出 Table I 的 13/13 个 OPE 有限尺寸矩阵元，
并保留官方示例列用于逐字段回归。优先检查：

- sector 和态的选择是否稳定；
- 球谐分量 `GetComponent(..., l, m)` 的约定；
- 正反向矩阵元与真空减除；
- `sqrt(15/8)` 等自旋归一化因子。

```powershell
julia --project=.. .\ising_low_n_check.jl --nms=4,6,8 --states=24 \
  --out=.\results\ising_table1_ope_n4_n8.csv
```

当前 particle-hole 分块要求偶数 `N_orb`，且本地安全上限为 8；脚本会在
启动前拒绝奇数尺寸和 `N_orb>8`。`build_ising_table1_reproduction.py` 将结果
整理成论文顺序的 13 行表。论文最终拟合使用最大六个尺寸（通常
`N=13..18`，有 DMRG 的通道可到 48），所以本地 `N=4,6,8` 结果只标为
有限尺寸诊断，不冒充论文外推。

官方示例的 `f_epsilon_epsilon_epsilon` 第二估计器以 `n_x` 矩阵元作分子、
却用 `O_epsilon` 作分母。代码保留该 legacy 列并标为不可用于拟合，同时
另存分子分母均使用 `O_epsilon` 的 corrected 列。

`O_epsilon(l=2)` 已通过局域密度与球面 Laplacian 构造；同一局域算符的
`l=0` 积分逐项回代原赝势 Hamiltonian，在 `N=4,6,8` 的相对误差均小于
`5e-16`。因此 `f_epsilon_epsilon_stress` 同时保存论文采用的
`O_epsilon(l=2)` 主估计器和 `n_x(l=2)` 交叉估计器。所有 13 项还保存统一
Table-I 相位约定下的 signed 列以及 `l=0/l=2` 正反向伴随误差。
这里的 `l=2` 局域化显式保持 Z2 对称，但 `l=0` 恒等式本身不能排除积分
为零而改变 `l=2` 的全导数/改进项；因此不把这一构造描述为唯一局域化。

### B. DQCP 已发表 OPE 基准

`so5_dqcp_ope.jl` 实现 Zhou–Hu–Zhu–He 论文 Appendix 的四个比值：

\[
f_{\phi\phi S},\quad f_{\phi\phi J},\quad
f_{\phi\phi T},\quad f_{\phi\phi\mathscr T}.
\]

论文约定中的群论/球谐因子分别是
`1, sqrt(3), sqrt(2), sqrt(15/8)`。脚本同时输出正反向共轭误差、
Hamiltonian 残差、`L^2` 和 SO(5) Casimir 标签，避免仅按能量序号认态。

```powershell
julia --project=.. .\so5_dqcp_ope.jl --nm=6 --states=24 \
  --out=.\results\so5_dqcp_ope_nm6.csv
```

`N_orb=6..10` 默认参数按论文逐尺寸使用：

| `N_orb` | 6 | 7 | 8 | 9 | 10 |
|---:|---:|---:|---:|---:|---:|
| `V/U` | 0.8617 | 0.8717 | 0.8904 | 0.9150 | 0.9437 |

论文 OPE 外推还使用 `N_orb=5`，但未公布该尺寸的耦合。本项目独立求解
`Delta_stress=3` 得到 `N_orb=5, V/U=0.86429`；代码已登记该点，且不再对
未知尺寸回退到 `N_orb=6` 参数。

### C. 统一大表

`build_master_table.py` 把以下数据写成长表：

- 每行显式标记 `model=ising_3d|so5_dqcp`；
- Ising 论文 `N=4` Table XI 的 17 个条目和论文给出的 13 个 OPE；
- 论文 Table VI 的 129 个非空 fuzzy-sphere 能级；
- Lambda=19 的全部 EFM 根及 `lambda_eff`；
- 预先声明的偶宇称配对和单独标记的启发式候选；
- fuzzy-sphere 已发表的四个 OPE；
- bootstrap 的七个外部参数/OPE 比值；
- 本地已经算出的 DQCP/Ising 有限尺寸谱与 OPE。

当前 Table II 的 12 个算符已在 `N_orb=6,7,8` 全部逐项复现；三个尺寸的
最大三位小数误差分别为 `4.76e-4, 4.90e-4, 4.98e-4`。本地资源策略不计算
`N_orb=9,10`。

```powershell
python .\build_master_table.py
```

无参数运行会自动吸收 `../results/so5_nm7_spectrum.csv`、
`results/so5_dqcp_ope_nm*.csv` 和 `results/ising_low_n_ope*.csv`。也可用
`--computed-spectrum` / `--computed-ope` 显式指定额外文件。

输出是 long format。每一行都带 `source`、`status`、`normalization` 和
`match_method`。其中 `unclassified_nearest_hypothesis` 只是画图/排查候选，
绝不等同于已确认 primary。

### D. 低 N 回归报告

```powershell
python .\build_low_n_validation.py
```

`results/low_n_validation.csv` 把谱和数值残差作为硬检查，把单尺寸 OPE
只标为 `finite_size_context`。当前基准为 11 项硬检查全部通过；不会把
低 N 的 OPE 与论文的 `N=5..9` 外推值做伪造的 pass/fail 判断。

## 规范警告

论文 Table III 直接报告

\[
(f_{\phi\phi T},f_{\phi\phi J},f_{\phi\phi S},
f_{\phi\phi\mathscr T})=(1.242(7),0.771(3),0.235(8),0.121(8)).
\]

其中 stress-tensor 系数和 bootstrap 常用的 `lambda_vvT` 不是同一规范。
主表保留论文原值，并把转换值放在单独一行；禁止在没有
`normalization` 字段的情况下直接比较。

## 新 OPE 的实施顺序

已发表的四个 OPE 通过后，再实现：

1. 用 singlet deformation operator 的真空到 `s` 矩阵元归一化，交叉测量
   `vvs`，并提取 `sss`、`stt`；
2. 构造 rank-2 traceless tensor 的显微代表元及 SO(5) Clebsch–Gordan
   归一化，提取 `ttt`；
3. 对每个 bootstrap representation/spin channel 保存完整矩阵元向量，
   而不是只保存 `lambda_eff`；
4. 对高密度能窗再使用 `K^dagger K` 区分 primary/descendant。

前两步的关键风险是 microscopic operator mixing；不能把任意 Hamiltonian
density 直接命名为 CFT 的 `s` 或 `t`。

`reference/so5_ope_target_registry.csv` 把 Lambda=19 所需的五个 `vst`
目标、已有 fuzzy 结果、当前实现状态和下一项归一化工作放在同一清单中。
