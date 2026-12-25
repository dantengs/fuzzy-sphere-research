# 单 (L,R) matrix-free 坐标独立科学审查

日期：2026-09-22。审查对象：`gamma_v0.0.1/src/singlet_coordinates.jl` 的 invariant-pair CAR 递推、packed Cholesky 独立坐标，以及 `src/vector_seed.jl` 两粒子种子。本文不宣称大 N 可扩展性或完整生产验收。

## 结论与精确范围

在实数 Condon–Shortley 约定下，新三角坐标构造的变换方向正确；所得 Krylov 向量确实属于单一 SO5 表示的 multiplicity 坐标，Hv 只需约化 D/E 因子，无需每次返回较大的固定权空间。前提是候选生成完整、所有必要 parent/RME 已生成，而且浮点选秩通过独立核验。

本轮明确的 primitive seed 为：

| 外部 SO5 行长 R | 内部 Sp4 最高权 | 最低粒子数 v | 轨道种子 | ell |
|---|---|---:|---|---|
| (0,0) singlet | (0,0) | 0 | 真空 | 0 |
| (1,0) vector 5 | (1,1) | 2 | Sym²(C^N) | N−1−ell 为偶数 |
| (1,1) adjoint 10 | (2,0) | 2 | Λ²(C^N) | N−1−ell 为奇数 |

这些外部、内部标签不能混用。`p` 是追加的不变对数量，因此 `physicalNe = v + 2p`；pair interaction 的 D 在 seed 层为空，但非真空种子的 one-body E 不为零。H 的 normal shift 必须使用实际粒子数 `(2N−1)physicalNe/N`。此次独立 raw CAR 测试显式传入 Ne=8，p=3，覆盖这项常数偏移；public 调用由 `build_channel` 从 Ne 和种子粒子数派生 p。

## 种子完备性的数学依据及边界

Fock 空间为 Λ(C⁴⊗C^N)。内部 Sp(4) 的二次算符交换代数由轨道 one-body E、全部对称轨道不变对 P† 及其共轭 P 构成 sp(2N)。其 fermionic Sp(4)–Sp(2N) duality 给出无重复的双群表示分解；参考 [Neergård, Fock space dualities, §II–III.2](https://arxiv.org/html/2005.13843)。

以下为本项目上的表示论推论：在一个固定内部 R 的 dual module 内，按粒子数分级，整个最低粒子数 primitive 模块被所有 P 湮灭。PBW 排序将任意生成元乘积写成 P†、E、P 的顺序；最低模块对 E 封闭且 P 将其湮灭，故对整个最低模块反复作用全部 P† 足以生成该 R 的 multiplicity 空间。这里的“整个”不能替换成一个任取 L 的种子。轨道角动量耦合只是对这些候选重新组织，不改变其张成空间。

两粒子时 Λ²(C⁴⊗C^N) 分成内部 Λ²4 配轨道 Sym²N，以及内部 Sym²4 配轨道 Λ²N。前者的辛无迹部分是 vector，后者是 adjoint。因此两种种子的全部允许 ell 都必须初始化。生成过程需保留所有允许不变对 ell；只有 Hamiltonian 的特定 pair interaction 可仅取 ell=N−1。

一般整数 SO5 行长 R=(r1,r2) 对应 Sp4 分区 (r1+r2,r1−r2)，最低粒子数为 2r1，其 primitive 轨道模块由转置 Young 分区描述。此陈述给出推广方向，不等于代码已经实现该 seed：一般情形仍缺完整的轨道 L 分支、重数坐标、初始 E、反对称/辛无迹验证及字符核对。当前应拒绝不在上表的 R；不能把接口接受任意二元组当作任意 R 已支持。半整数 spinorial 行长也不在当前整数标签契约内。

## 三角坐标和算符公式

令 C_sel 的列为选中的 coupled candidates，G_sel=C_selᵀC_sel=L Lᵀ，L 为正对角 lower triangular。定义 Q=C_sel L^(−T)，则 QᵀQ=I。

对新候选 c，g=C_selᵀc、d=cᵀc。令 z=L^(−1)g，Schur residual 为 d−zᵀz。独立时把 `[zᵀ,sqrt(residual)]` 加为 L 的最后一行，公式正确。此过程仅保存 selected labels 和 packed L，不需要完整候选 Gram 或显式 Q/W。

任意 pair-created candidate 的正交坐标为 D_column=Qᵀc=L^(−1)g。若 `out=Q_outᵀ T C_sel,in`，则 E=`out/L_inᵀ`；对每一行做 lower solve `L_in \ transpose(out_row)` 正是该右乘逆转置，不应改为 upper solve。原 CAR Gram 和 one-body 递推的算符恒等式不依赖具体正交基，只要每层 D/E 使用一致规范即可沿用。

## Parent closure 与数值验收

固定最终 L 的 density action 仍含 E_(L,J,k) E_(J,L,k)，所有 k=0,…,N−1 的 triangle-allowed J 必须保留。当前最终层保留 |J−L|≤N−1，并只生成涉及目标 L 的 E，以及 number-operator 对角，是充分的最终 action closure；中间粒子层仍必须完整。被限制的最终层不能继续用于递推，代码的禁止扩展检查有必要。

顺序 Cholesky 使用固定阈值不是严格的秩证书。它可能受候选顺序、病态性和前层误差影响；显著负 Schur residual 必须报错，接近阈值的残差不能直接宣称物理上为零。验收至少结合独立字符重数、单向量原始 CAR 的范数/正交及 H-action residual。仅“选出预期数量”或 number-operator 恒等式通过均不够。复数扩展须将所有转置改为共轭转置并重新核验，本文只认可当前实数约定。

## 已执行的种子验证

脚本：`gamma_v0.0.1/test/vector_seed.jl`。

结果：`gamma_v0.0.1/test/vector_seed_results.toml`。

N=2,4,6，vector/adjoint 共六组，336/336 checks 通过。全部磁分量的 one-body 原始 CAR residual 最大 4.774e−15；两个 SO5 simple positive roots 的 residual 最大 3.511e−16；全部不变对湮灭 residual 为 0；轨道最高权 residual 最大 1.405e−15。测试每次只处理一个两粒子 Fock 向量，没有完整多体 W/H。这些结果只核验种子，不自动核验任何后续高粒子数层或 ARPACK 谱。

追加的 N4 单态链条验证：`gamma_v0.0.1/test/raw_car_witness.jl`，结果 `review/gamma001_feasibility/raw_car_results.toml`，含四个源文件 SHA256。两种 R 各取一个最低 Ritz 向量，以 packed Lᵀ solve 单向量递归展开，并直接用四费米项和 CAR 计算 Hψ；不保存完整基列缓存或 W/G/H。

| N=4, Ne=8, g=−0.9437 | 目标维数 | 单态能量 | 原始 H 本征残差 | 原始范数误差 |
|---|---:|---:|---:|---:|
| vector R=(1,0), L=0 | 3 | 5.654708580736213 | 2.3011e−13 | 3.1e−15 |
| adjoint R=(1,1), L=1 | 8 | 8.955455822078930 | 2.3659e−13 | 6.4e−15 |

626/626 checks 通过；SO5 simple-root 残差最大 4.338e−16，轨道 L+ 残差最大 2.299e−15。它们同时支持这两个向量的实际最高权标签和 H action，但不证明完整低能谱、简并重数、离散 C 分解或大 N 验收。

## 内存边界

删除完整候选 Gram 和 W 是真实改变；packed L 仍需 r(r+1)/2 个 Float64，D/E 的约化矩阵块也可稠密。层数、所有中间 L 以及最大独立秩可能主导构造峰值。Hv 从上下文剥离后只保留必需 RME 与工作向量，但这不消除构造期间的峰值。必须分别测量预计算与求谱的 RSS/耗时；当前证据不支持 N8/N10/N12 可扩展性、稀疏 CFP、线性内存或并行效率结论。
