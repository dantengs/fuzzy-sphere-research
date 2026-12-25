# N=12 相干家族检验

**结论：相干版本独立确认了非相干版本的结论，而且给出的代数检验更严格。** 47 个 primary 的家族生成的后裔子空间在完整槽内恰好填满共形表示论的预期：秩为 103/103，缺额为 0。检验区内没有不属于任何家族的方向，也没有两个家族生成同一方向。所以 v3 的 primary 集合在这批数据上既不漏判，也不重复计数。

规则在运行前冻结，见 [protocol.md](protocol.md) 和 freeze.json（原路径 `freeze.json`）。输入只有 v3 的 KK 边和 v3 冻结结果。代码不读取非相干版本的结果、文献值或旧标签；两版的对照放在冻结后的 readout.py（原路径 `readout.py`） 里。

## 方法

非相干版本沿 \(K\) 像向下找父态，只用平方矩阵元。相干版本方向相反：

1. **符号对齐。** 有些目标窗口不在块规范内（`guarded_lowest_window`）。这些窗口的每一行用反向块规范边定出一个符号 \(\sigma_t\)。
   - 符号残差 1.6e-11，两个来源给出的符号全部一致。
   - 对齐后，ΔL=0 映射的对称性误差为 3.5e-11。这一项不参与定符号，是独立核对。
   - s0_s2 各块正反两个方向都有，两者之差为 1.8e-14。
   - 共得到 27 个块间映射 \(\Phi_{c\leftarrow b}\)，都在块规范内，带符号。
2. **生成后裔子空间。** 从 60 个 primary 方向（47 个集中、13 个分散）出发，逐级作用带符号的 \(P\) 部分。
   - \(P\) 部分为 \(\Phi\odot(1-f_m)\)，\(f_m\) 与 v3 相同。
   - 第 \(n\) 级、自旋 \(j\)、宇称 \(P\) 的槽，取前 \(m\) 个左奇异向量，\(m\) 是共形表示论的预期数；J 和 T 扣除 null 模。
3. **分解本征态。** 每个 (块, C₂, X, P) 扇区里，把所有家族的 0 级向量和完整槽基做 Löwdin 正交化，再把每个本征态投影上去。父态之间的干涉因此自动计入。

## 代数检验

三种拆分（hard、switch_0.25、switch_0.50）的结果几乎相同，下面给 hard 的数字。完整数据见 summary.json（原路径 `results/summary.json`）。

| 检验 | CFT 预期 | 实测 | 含义 |
|---|---|---|---|
| 完整槽的秩 | 103 | 103，缺额 0 | \(P\) 像给出足够多的独立后裔 |
| 冗余比 \(\sigma_{m+1}/\sigma_m\) | 0 | 中位数 0.005，最大 0.021 | 多出的路径向量线性相关，对应 \([P_\mu,P_\nu]=0\) |
| 禁止槽比值（22 个） | 0 | 最大 0.023 | 表示论不允许的槽几乎没有 \(P\) 像 |
| 检验区残差最大本征值 | 0 | 最大 0.078 | 没有不属于任何家族的方向，即没有漏判 primary |
| 不同家族子空间最大 cos² | 0 | 0.016 | 没有两个家族生成同一方向，即没有误判 primary |
| 检验区态的覆盖度 | 1 | 最小 0.922 | 97 个态全部被家族覆盖 |

禁止槽里有几类值得单独看（slots.csv（原路径 `results/slots.csv`））：

- **标量第 2 级 j=1。** 比值 4e-4–8e-4。它正是 \(P_{[\mu}P_{\nu]}\) 的反对称部分，直接检验 \([P_\mu,P_\nu]=0\)。
- **J 的 \(\partial\cdot J\) 槽。** 比值 0.011。
- **T 的 null 槽。** 比值 0.018。

后两项与非相干版本的 null 通道结论一致。

**完整槽的 Rayleigh 能量。** 这是子空间本身的 \(\langle D\rangle-\Delta_F\)，不依赖本征态怎么分配：

| 级 | 完整槽数 | 平均 | 范围 |
|---:|---:|---:|---|
| 1 | 56 | 1.012 | 0.781–1.307 |
| 2 | 30 | 2.023 | 1.701–2.383 |
| 3 | 8 | 2.984 | 2.665–3.397 |
| 4 | 4 | 4.268 | 4.018–4.554 |
| 5 | 1 | 5.310 | — |

第 1–3 级与整数相差不到 0.02。第 4、5 级偏高约 0.3，样本也少，与 Δ≳5 处有限尺寸偏差增大的趋势一致。

## 逐态结果

| v3 判定 | primary | descendant | mixed | uncovered | 随方法变化 |
|---|---:|---:|---:|---:|---:|
| robust（47） | 47 | — | — | — | — |
| low 与 sensitive（145） | — | 69 | 39 | 36 | 1 |

- **primary**：47 个，与 v3 robust 集合逐态一致。
- **descendant**：69 个，按级分的 \(\Delta_t-\Delta_F\) 平均为 1.013（43 个）、2.045（20 个）、2.932（5 个）、4.446（1 个）。
- **uncovered**：36 个，全部在检验区之外，最低的在 Δ=5.08，覆盖度都不超过 0.87。原因是它们所在的槽靠近 frontier，不算完整槽，因而不进入分解。这不是漏判 primary 的信号。
- **随方法变化**：1 个，s0_s1_L2 #13（5.056）。hard 拆分下最大份额 0.896，两种 switch 为 0.906 和 0.908，紧贴 0.90 门槛。
- **mixed**：40 个（hard），可以分成三类，见 mixed.csv（原路径 `results/mixed.csv`）。
  - **含分散 primary 方向**：28 个。这些是 13 个分散方向的组成能级，本来就一部分是 primary、一部分是后裔。
  - **同一表示里两个家族的后裔**：11 个。两个家族的后裔近简并，本征态是它们的相干叠加。
    - (2,0)：(2,0) 标量（1.47）第 3 级与 (2,0) 自旋 2 primary（3.34）第 1 级，在 L3 的 4.09 和 4.26 处约各占一半；更高各级也在这两个家族之间分配。
    - (1,0)：φ（0.59）第 4 级与 (1,0) 自旋 2 P+ primary 第 1 级，在 4.76 和 4.91 处约 0.85/0.14。
  - **primary 与后裔**：1 个，s0_s1_L3 #12（5.270），0.888 是后裔，0.096 是 primary。

## 与非相干版本对照

对照见 readout.json（原路径 `results/readout.json`） 和逐态表 state_table.csv（原路径 `results/state_table.csv`）。

| 非相干 \ 相干 | primary | descendant | mixed | uncovered |
|---|---:|---:|---:|---:|
| primary | 47 | — | — | — |
| descendant | — | 62 | 4 | 10 |
| mixed | — | 7 | 36 | 26 |

- 两版都判为 descendant 的 62 个态，家族和级全部相同。
- 7 个非相干 mixed 在相干版本中成为 descendant。计入干涉后，原来按比例分到两个家族的权重集中到了一个家族。
- 4 个反方向变化，都在近简并的 (2,0)、(1,0) 家族对里。
- 非相干版本的 2.1 个“禁止占据”在相干版本中不出现：禁止槽不建子空间，而禁止槽比值 ≤0.023 说明 \(P\) 像本身几乎不进入这些槽。
- 相干版本更保守：不完整槽不进入分解，所以有 36 个高能态记为 uncovered，非相干版本则仍给出了家族份额。

## 限制

- 舍去了 3 条到 L=4 的边，经 L=4 的路径缺失。完整槽的秩仍然全部达到预期，说明这一缺失对 \(j\le3\) 的槽影响不大。
- 只有 N=12。近简并家族的混合是否随 N 增大而减弱，要靠跨尺寸比较。
- 第 4、5 级的完整槽很少，只有 4 个和 1 个。
- 没有与文献或旧 P/D 标签对照。

## 复现

```
$env:OPENBLAS_NUM_THREADS='1'
python -B test_coherent.py
python -B coherent.py run <N12_latest_blind_20261028>/inputs <N12_latest_blind_20261028>/threshold_from_raw.json
python -B readout.py
```

- test_coherent.py（原路径 `test_coherent.py`） 有 5 项合成测试，全部通过。其中一项用玩具谱检验相干混合：本征态 e1 由 cos θ 份后裔与 sin θ 份 primary 组成，两个权重都精确复现。
- 复跑到另一目录后，6 个输出文件与 `results/` 逐字节一致。

## 文件

- 规则与冻结：[protocol.md](protocol.md)、freeze.json（原路径 `freeze.json`）。
- 冻结前的符号与映射探测：`audit/preflight_probe/`，其中 probe_maps.out（原路径 `audit/preflight_probe/probe_maps.out`） 是映射探测的输出。
- 主程序 [coherent.py](coherent.py)，输出在 `results/`：
  - state_families.csv（原路径 `results/state_families.csv`）：逐态标签；
  - slots.csv（原路径 `results/slots.csv`）：逐槽的秩、奇异值、冗余比和能量；
  - sectors.csv（原路径 `results/sectors.csv`）：逐扇区的重叠、残差和覆盖度；
  - families.csv（原路径 `results/families.csv`）、maps.json（原路径 `results/maps.json`）、summary.json（原路径 `results/summary.json`）、receipt.json（原路径 `results/receipt.json`）。
- 冻结后读出 readout.py（原路径 `readout.py`）：readout.json（原路径 `results/readout.json`）、mixed.csv（原路径 `results/mixed.csv`）、state_table.csv（原路径 `results/state_table.csv`）。
