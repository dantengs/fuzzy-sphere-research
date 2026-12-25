# O(5) 直接分解优化与公平基准（2026-10-02）

本目录继续 `o5_v0.0.1`，以提交 `7710b53` 的无 Fock 收缩后端为对照。
`FastPairKernel` 是数值内核名称，与 Codex 对话的 Fast/正常响应速度设置无关。

## 改动

1. 三对以内使用精确闭式 Wick 收缩，四对纯 vector 继续使用原递推。
2. 对互不重叠的 scalar/vector 模式精确因子化；合并相同 Kronecker 因子。
3. 将小型味迹缓存从总预算中单独划出，避免它被大批临时重叠不断逐出。
4. 单粒子空间内把 Hamiltonian 插入重新展开到规范 CG pair；逐次检查重构误差。
5. 同一算符模的插入态合并成唯一 pair-word 列表，流式计算 `C†GC`，不常驻大 union Gram。
6. 仅在 singlet、L=0 中使用精确协变性，允许选择 orbital `m=l` 与内部最高权分量；
   保留因子 `2l+1` 和5。密度l=0取解析常数项，密度l=1由总角动量消灭。
7. 精确计数每个 Nv 的目标重数；一个 Nv 的基底已完整时停止生成其冗余候选。
   这只减少建基工作，Hamiltonian 仍保留 Nv→Nv±2 的连接。

旧 `contractions` 的默认算法保持不变。只给 `CoupledEngine` / `build_contracted_basis`
增加可选内核工厂与固定Nv重数参数，新功能显式从本目录调用。

## 入口

```powershell
python o5_v0.0.1/optimized_20261002/validate_optimized.py --n 4 --full-h
python o5_v0.0.1/optimized_20261002/validate_optimized.py --n 6
python o5_v0.0.1/optimized_20261002/benchmark_worker.py --backend canonical --n 6 --representative highest --cache-mib 16 --seconds 120 --output o5_v0.0.1/optimized_20261002/results/my_n6.json
python o5_v0.0.1/optimized_20261002/run_benchmarks.py
```

Python 接口：

```python
from optimized_20261002.sector_counts import build_optimized_basis
from optimized_20261002.batched_hamiltonian import assemble_hamiltonian

b = build_optimized_basis(6, 0, "singlet", kernel_mib=16, max_seconds=120)
hb, info = assemble_hamiltonian(b, canonical_singlet=True,
                              representative="highest", max_seconds=120)
h = b.orthonormalize_matrix(hb)
```

这里的基底和 Hamiltonian 生产路径均不调用 Fock 波函数展开。
`validate_optimized.py` 的独立参考阶段仍会使用旧 Fock 方法，且与性能计时分离。
一般通道保留通用完整模求和。完整 H 的已实现范围为 N4，以及 N6 singlet L0。

## 基准口径

- 固定同一模型、`U1=.197,h1=-.0985`、singlet L0、双精度和完整目标谱。
- 每次独立 Python 进程、按顺序运行、BLAS 环境单线程，没有同时运行的本任务计算。
- 分开报告建基、算符构造、求解、总时间及真实进程峰值工作集（Windows RSS 对应量）。
- N4含“先建142维母空间、再投影到5维”的参考路线；N6不构造8772维稠密母矩阵。
- N6的 sparse 与 contraction 各路线都已经是同一个22维目标块，不能把它们描述成
  未分解／已分解的维数比较。
- 已完成的正式比较方案均运行3次，报告中位数和范围；探索记录不混入正式汇总。
- 超时只给时间下界，不进入完成时间中位数，也不产生部分谱。

运行配置、逐次结果、各算符模统计和摘要在 `results/benchmarks/`。
最终解释及性能边界见 `RESULTS_20261002.md`。

## 数学与内存边界

缓存预算仅约束缓存记账，并不包含所有 Python 对象、注册因子或进程运行时。
规范pair投影只在至多6n维单粒子矩阵上操作，不是对多体母空间作投影。
所有保留与剪枝都是精确恒等式/选择规则，不采用小系数截断换取秩或速度。
Gram仍需d²存储，CG树与收缩数量仍可能快速增长；N8探测不代表大尺寸能力已经验收。

历史 `PROVENANCE_20261001.json` 对应原提交 `7710b53` 的源码与收据。
新源码及被扩展的公共API由 `PROVENANCE_20261002.json` 绑定；历史数值结果不重写。
