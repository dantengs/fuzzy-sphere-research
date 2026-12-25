# o5_v0.0.1 — 直接 (L,R,p) 建基原型

分支：`o5_v0.0.1`。基于不可变 tag `Zhou_v0.0.3-freeze`，提交
`541543104f00677adcaebbd1adfd61806df92130`。冻结 DQCP 代码不改。

本版做实际基底、实际六味 O(5) Hamiltonian 作用和小尺寸求谱。
它不先枚举固定 M/L 的母基底，不求 Casimir 零空间，不保存稠密母空间到子空间的变换矩阵。
**它仍需按需展开稀疏费米态，不是已经完成的、完全摆脱 Fock 展开的 CFP 生产后端。**

## 模型与支持范围

- 六味：`(+e1,-e1,+e2,-e2,0,scalar)`，模式按轨道 m 递增、每轨道六味排列。
- `Ne=Norb`，`s=(Norb-1)/2`，`R²=Norb`；允许轨道上不同味的多占据。
- 通道：`singlet=(0,0,+)`、`vector=(1,0,-)`、`tensor14=(2,0,+)`、`adjoint10=(1,1,+)`。
- `(lambda1,lambda2)` 是 B2 正交坐标；内部反演 `p=(-1)^Nv`。
- 当前 creator 生成器支持偶数 Norb。奇数 Norb、相反内部奇偶性、其他最高权尚未实现，不能解释成空空间。
- 已导出的 Hamiltonian 支持偶数 Norb=4,6；本版完整验证 L=0,1,2。
- 约化矩阵的稠密求谱明确限 `d<=512`。这是小尺寸验证接口，不宣称可用于 N10/N11。
- 实验耦合 `U1=.197,h1=-.0985` 仅用于代码对照，未宣称是临界耦合。

## 直接构造方法

五味 vector 的指标由 δ 收缩成 singlet pair。scalar 味另构造 scalar-scalar pair。
针对 vector/14/10，分别加入 vector-scalar、最高权 `v+v+`、`v+ w+` seed。
所有 pair 的轨道 CG 和中间角动量被完整枚举，直接耦合到总 `L,M=L`。
费米位串乘法按 CAR 处理交换符号与重占据禁戒。

对于偶数 Norb，内部对称 pair（δ、scalar-scalar、14 seed）取偶 J；
10 seed 取奇 J；vector-scalar seed 可取全部 J。
O(5) 不变量理论保证 δ pair 加这些 seed 张成所选四个 canonical parity 通道；
单 ε 对应相反内部奇偶性，两个 ε 可化为 δ，不需在这四类通道另加 epsilon seed。
本版没有把“只取 J=0 配对”当成完整建基。

原始候选以小 Gram/增量 Cholesky 去重，保留独立的非正交候选，避免对候选显式
Gram–Schmidt 造成稀疏支撑膨胀。维数由独立整数 character 计数强制核对；
传入一个错误的更小 `expected_dim` 会报错，不允许以它截断基底。

令 `B` 是这些候选、`S=B†B=C C†`。计算使用隐式正交基
`Q=B C^{-†}`，并只在 d 维空间求谱。完整 Fock 的 `HQ-Qh` 残差另外检查，
不会只凭投影后的矩阵 Hermitian 就宣称正确。

## 复用 Zhou v0.0.3 的内存策略

这里是把适用的策略实现到新数据结构，**没有把 Python 原型包装成原 SO3lver 的调用结果**。

| 冻结版思路 | 本版对应实现 |
|---|---|
| 段算符有界缓存与复用 | primitive pair cache、候选 sparse 展开 LRU、Hamiltonian determinant 列 LRU |
| 避免每个 worker 一份完整输出 | 串行列归属装配；每次只保留一个 `H*b`，没有每 worker 的母空间输出副本 |
| 按阶段释放 | 候选 memo 逐次释放；装配列完成后释放；一个 `(L,R,p)` 完成后释放对象 |
| 缓存物理身份精确绑定 | 每个 cache 对象绑定 Norb/pair 系数或完整 Terms；不跨模型混用 |
| 原子、带校验的断点 | 仅保存耦合树、归一化、Cholesky 和标签；JSON/SHA256 验证，损坏拒绝读取 |
| 小任务不盲目启动大量线程 | 单进程、小约化矩阵；未声称获得高核数并行加速 |

Pair/basis cache 的限额计量 sparse payload，包含状态字典及键值，**不含 LRU 元数据、
耦合 recipes、临时展开及 Python/NumPy 运行时**。Terms 列 cache 使用保守的字节估算。
缓存限额不等于进程 RSS 硬上限；本版分别记录实际进程峰值和缓存 payload。

## 重现

在仓库根目录运行。Python 需要 NumPy；独立 CG 回归检验另需 SymPy。
已保存 Julia 导出的 Terms，因此日常验证不要求本机安装完整 FuzzifiED。

```powershell
python o5_v0.0.1/run_validation.py --n 4 --output o5_v0.0.1/results/n4
python o5_v0.0.1/run_validation.py --n 6 --output o5_v0.0.1/results/n6
python o5_v0.0.1/check_regressions.py
python o5_v0.0.1/benchmark_memory.py
```

快速单块：

```powershell
python o5_v0.0.1/run_validation.py --n 6 --channels singlet --L 0 --basis-cache-mib 0.05 --basis-only --output o5_v0.0.1/results/small_cache
```

`results/n4`、`results/n6` 保存各块维数、最高权检查、Gram 条件数、全部约化能量、
低三态完整空间残差，以及每个 Hamiltonian 分量的闭合性。
`basis/` 内的 JSON 只含生成 recipes/小 Cholesky，没有位串展开。

## 独立验证与来源

- `count_irreps.py`：外幂 character → B2×SO3×内部奇偶性重数；小尺寸再用 Kostant 重建。
- `check_regressions.py`：SymPy CG、N4 独立 Fock 全谱、缓存与秩阈值变动、空通道及坏输入、损坏断点。
- `oracle/`：实际 O5Vector Hamiltonian 的 density/gradient/field/L2/C2 Terms。
- 原生参考使用已有 FuzzifiED1.3 运行时；冻结2.0.1的实际 term/model 源码另作
  逐算符串、逐系数对照，在 N=3,4,6 完全一致。没有声称完整2.0.1 native ABI 已运行。
- 独立的 N4 对照允许显式建立小母空间，仅位于 oracle 中；直接建基主程序不调用它。

## 当前限制

按需展开节省的是常驻 embedding；每次展开本身仍有时间和临时内存成本。
很小的 cache 可能因反复生成同一候选而变慢。更大 Norb 可能先触及单候选 support
上限；这意味着需要真正约化的内积和 CFP 矩阵元递推，不能把放宽内存上限当作解决方案。
本版的价值是打通正确的小尺寸结果，量出实际成本，并留下可替换的 lazy basis 接口。
