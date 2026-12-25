# N10 四生产扇区的精确表示/离散字符维数契约

日期：2026-09-21。N=10个轨道，单粒子j=9/2，半填充Ne=20，四分量Spin(5)基本spinor。这里的数字是**完整指定表示空间的维数**，不是低能求态数预测。没有构造H、投影基或调用本征求解。

## 新运行结果

| 生产扇区 | L | q | C | X1,X2,X | exact-L固定q | 生产compact | SO5目标表示 | 完整目标维数 |
|---|---:|---|---:|---|---:|---:|---|---:|
| scalar | 0 | (0,0) | + | +,+,+ | 1,861,956 | 119,999 | singlet | **8,270** |
| stress | 2 | (0,0) | + | +,+,+ | 9,019,024 | 569,440 | singlet | **38,579** |
| descendant | 1 | (0,0) | − | +,+,+ | 5,522,928 | 346,928 | singlet | **23,138** |
| vector | 0 | (1,1) | − | 不选,不选,− | 1,567,456 | 394,353 | vector 5 | **22,242** |

生产字符与 `experiments/raw_coordinates.jl:33–51` 一致。L1 descendant的C必须为负，不能照搬stress的C正。vector所需为L0、q11；L2的vector表示缓存不是本扇区缓存。

## 整数计算

新脚本 `count_sector_contract.py` 从单味占据生成多项式重新计算固定粒子数的权重W(2M,q1,q2)。四种味的粒子数满足n1−n3=q1、n2−n4=q2、sum n=20，逐项卷积，无Fock向量展开。

轨道exact-L字符由W(2L)−W(2L+2)提取。内部最高权(a,b)重数使用Sp4四条正根(1,−1)、(0,2)、(1,1)、(2,0)的Weyl分母。singlet最高权(0,0)，vector最高权(1,1)。C插入字符使用实际粒子空穴/旋转置换的固定构型与费米符号，沿用 `models/SO5DQCP/src/symmetry.jl:21–32` 的C=P Ry口径；不是未经核对的“减半”。

| 扇区 | SO5重数m，尚未分C | multiplicity空间C迹t | 选择 | (m±t)/2 |
|---|---:|---:|---|---:|
| scalar | 16,242 | 298 | C+ | 8,270 |
| stress | 76,848 | 310 | C+ | 38,579 |
| descendant | 45,996 | −280 | C− | 23,138 |
| vector | 43,846 | −638 | C− | 22,242 |

production compact维数另外用有限群字符平均计算：前三扇区16个C/X1/X2/X组合，vector使用4个C/X组合。每个非平凡组合在M=L和M=L+1的迹分别由两套已有独立实现精确核对：粒子数保持变换的递归提取/正向生成函数；粒子空穴变换的character-Burnside/生成函数。全部一致。C全权字符还核对了解析与采样二次符号多项式。

## 为什么vector的q11、X−正好保留一份

spinor权依次为(1,0)、(0,1)、(−1,0)、(0,−1)，且

`wedge^2(4) = 1 + 5`。

5维表示的最高权(1,1)由`e1 wedge e2`实现。它的权空间是一维；J12=0，故该态属于辛无迹的5维分量。代码中的X交换e1↔e2、e3↔e4，因此

`X(e1 wedge e2) = e2 wedge e1 = −e1 wedge e2`。

故选择q11、X−在每个vector副本中保留恰好一个分量，**不会把22,242再除以二，也不乘五**。脚本精确核验三个内部离散生成元保持J；它们在singlet上均为+1，不会再次切分singlet副本空间。

## 可复现与边界

```text
python research/N10_group_theory_20260921/count_sector_contract.py
```

本次运行16.58秒，生成 `sector_contract.json`，含所有有限群迹、精确维数、源文件SHA256及检查标记。复用的字符支持来自 `research/stress_singlet_dimensions_20260921/count_dimensions.py`、`research/all_so_blocks_N9_N12_20260921/build_tables.py` 和JSON记录的独立exact-census源。

这证实目标维数/字符契约；不证明目标投影基已经生成、Hd/Hp缓存存在或完整低能能窗已经闭合。低能预算仍是另一项按能窗和guard更新的预测。
