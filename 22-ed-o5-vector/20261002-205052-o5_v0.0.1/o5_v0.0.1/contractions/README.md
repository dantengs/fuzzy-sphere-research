# O(5) 配对收缩后端：2026-10-01

本目录把 `O5_direct_decomposition_derivation.tex` 的精确配对重叠公式接到实际
SO(3) CG 树、O(5) 最高权候选与 Hamiltonian。它与原 `direct_basis.py`
使用同一候选族，但建基内积不再调用稀疏 Fock 波函数展开。

## 生产路径

1. `coupled_basis.py` 把 pair 写成 `A=K⊗F`。`K` 是 n×n 的轨道 CG 矩阵，
   `F` 是6×6味矩阵；反对称化为 `Fraw-(-1)^(n-1-J)Fraw.T`，以真实两粒子范数归一化。
2. 耦合树展开为有限个 **pair-product** 的线性组合；不是占据位串展开。
3. `pair_kernel.py` 按连通 Wick 环提取 `exp(Tr log(1+WZ)/2)` 的多线性系数。
   迹分解成轨道迹与味迹，严格为零的味环跳过轨道乘法。
4. 以收缩得到的 Gram 元增量选出独立候选，独立 character 计数强制核对完整维数。
5. `hamiltonian.py` 将球谐密度写成一体矩阵 `E(O_lm⊗G)`，在 pair 上作
   `hA+Ah.T` 插入，以插入后的 pair-product Gram 计算 `E†E`。
   这保留原 Hamiltonian 的一体收缩，不把四体项错误地当成无收缩的乘积。

在 L=0、内部 singlet 空间，由旋转/内部协变性，density 的 m=0 项乘 `2l+1`，
vector-gradient 的 m=0、零权内部分量乘 `5(2l+1)`。其他通道使用完整模求和。
独立测试已经比较完整模求和与此缩减。

## 运行

从仓库根目录使用原型同一 Python/NumPy 环境：

```powershell
python o5_v0.0.1/contractions/run_decomposition.py --n 4 --reference --output o5_v0.0.1/contractions/results/n4
python o5_v0.0.1/contractions/run_decomposition.py --n 6 --reference --output o5_v0.0.1/contractions/results/n6
python o5_v0.0.1/contractions/run_hamiltonian.py --n 4 --channels singlet vector tensor14 adjoint10 --L 0 1 2 --reference --output o5_v0.0.1/contractions/results/H_n4
python o5_v0.0.1/contractions/kernel_tests.py
python o5_v0.0.1/contractions/test_boundaries.py
python o5_v0.0.1/contractions/benchmark_backends.py
```

`--reference` 在生产构造完成后，另外调用旧 Fock 展开核对所有 Gram 元和 field 矩阵。
它是验证代码，不是新算法的实现依赖。去掉该标志即可只运行收缩分解。
生产构造与 Hamiltonian 测试期间会把旧 Fock 接口替换成抛错哨兵，阻止隐式回退。

基底文件保存在结果目录的 `basis/`：耦合树、范数、Gram、Cholesky，附原子写入的 SHA。
文件中没有完整 Fock 坐标或母空间矩阵。运行器目前不会自动复用旧结果文件。

## 支持范围

- `1+、5-、14+、10+` 四类 canonical parity；偶数 Norb。
- pair kernel 最大四对，当前实际验收的完整分解为 Norb=4,6，L=0,1,2。
- 小尺寸稠密目标 Gram 默认上限512维；未声称支持全部 O(5) 表示或高N。
- 完整 Hamiltonian 的正式验收范围和任何超时尝试以 `RESULTS_20261001.md` 为准。
- Coupling `.197,-.0985` 仅是同模型数值对照点，不是临界耦合的新测量。

## 内存与时间边界

Scalar LRU 以保守的字节记账控制；单粒子矩阵注册表另行统计，不属于该 LRU 限额。
CG 多项式有 support cap，目标 Gram 有 dimension cap，构造与 H 有协作式时间检查。
这些不是操作系统 RSS 硬上限。单次矩阵运算、注册或内核收缩仍可能跨过检查时点。
触发保护时不返回部分基底或部分 Hamiltonian 作为物理结果。

无 Fock 展开不等于无指数成本：pair 数、连通收缩、磁量子数求和、候选冗余与 d² Gram
仍可能增长。小N的原位串方法非常快，新后端暂不应作为普遍加速替代。
对比结果同时报告常驻基底表达、收缩缓存、实际进程峰值及耗时。

## 验证文件

- `kernel_tests.json`：随机复数、重复 pair、Pauli 零态、复合插入和缓存逐出。
- `results/n4`、`results/n6`：完整联合分解、逐元 Gram、最高权、field 参考。
- `results/H_n4`：12块完整谱及三个独立 Hamiltonian 分量对照。
- `tests/`：球谐密度因式分解、协变缩减及独立 H 检查；超时记录单独保留。
- `results/backend_comparison.json`：同一 N6 singlet L0 的隔离进程实测。

原先 `o5_v0.0.1/PROVENANCE.json` 仍记录初始冻结原型；新增文件由本目录的
`PROVENANCE_20261001.json` 单独绑定，不修改历史数值收据。
