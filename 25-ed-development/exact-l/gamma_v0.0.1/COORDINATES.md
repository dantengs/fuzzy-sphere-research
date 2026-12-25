# 单表示耦合坐标的实现与边界

本实现采用用户随后授权的分块 Hv 路线，取消“必须先生成显式稀疏 H”的条件。固定 SO5 表示由 primitive seed 与内部不变 pair 生成；没有在大空间求谱后筛 R。当前代码只开放 N=2、4 的 singlet、vector、adjoint 三类：外部 SO5 正交行长分别为 (0,0)、(1,0)、(1,1)，内部 Sp4 正交最高权分别为 (0,0)、(1,1)、(2,0)。文件名 `singlet_coordinates.jl` 是最初的开发名，现已接入后两类经单独核验的 seed；这不代表支持任意 R。

令 c_j 为“正交 parent × invariant pair”耦合到目标 L 的候选。对于已选的独立候选 C，只保留其 Gram 的行压缩三角因子 F，满足 C†C=F F†。每个新候选只计算 g=C†c 与 d=c†c，解 z=F\g，检查 Schur residual d−z†z。它独立时加入一行 [z†,sqrt(residual)]。没有装配候选数平方的完整 Gram，没有做整个 Gram 的稠密本征分解。

实际正交坐标对应 Q=C F^(−†)，但程序不生成 Q、不生成 F 的逆，也不存完整 W。pair 创建的约化矩阵元是 D_column=F\g。onebody 张量先作用于选出的 incoming candidates，得到 B=Q_out† T C_in，然后逐行三角求解 E=B/F_in†。原 CAR 递推的每个 parent/角动量求和都保留，不把群论投影误当作 primary 识别。

三角因子本身仍需 r(r+1)/2 个实数，三角求解仍为 O(r²)；这不是免费坐标变换，也不是稀疏 CFP 的证明。D/E 仍可能是稠密约化矩阵元块。构造阶段的 D 集合把全部所需 candidate overlap 分散在物理 pair RME 块中，因此不能宣称消除了所有“rank × candidate”大小的数据。实际减少的是完整候选 Gram、显式坐标逆变换 W，以及完整 H 的装配与保存。

最终 H 仅保留所需 D/E 块并由小块乘法作用。`build!(...;retain_history=false)` 在每层完成后即释放前层 D/E 以及已用完的 selected/factors，保留 dims/metrics；默认 true 仅便于独立小 N 单向量展开核验。public entry 使用 false。父级 public entry 返回 H 后，剩余建基 context 和未被 H 引用的 RME 可释放；Hv 不保留 context，也不执行向旧大空间的展开或回投。验证中的单个向量展开属于小 N 科学核验，不在计算路径中。

递推中间层保留全部必要角动量 parent。最后一层求目标 L 时，密度项仍需要 k=0…N−1 允许的中间 J；因此保留 abs(J−L)≤N−1 的 final 多重态，并构造 E_(L,J,k)、E_(J,L,k)，不是只留下目标 L 再漏掉其它项。这个 final 层不允许继续添加 pair，代码会拒绝把删减后的 RME 当成完整 parent。

数值选择采用顺序 Cholesky，尚非经证明对大 N 稳定的 rank-revealing 方法。显著负 Schur residual 硬失败；接近设定阈值一个数量级以内的 residual 也硬失败，避免用浮点噪声自行决定新坐标。N2/N4 的全 L 半填充秩另与独立整数 Weyl-character 计数核对；RME 的数算符与全部磁分量共轭关系另行核验。维数吻合及内部恒等式仍不能取代 Hamiltonian 的独立物理核验。

`test/coordinates.jl` 的六个案例已实际完成，对 N2/N4、三类表示的全部 L 进行对照；结果保存在 `test/coordinate_results.toml`。它不构造完整 H/W/Gram，也不运行原大空间算符。这个范围之外的表示、较大 N 的稳定性、并行效率、内存峰值与生产规模可用性均未测量，不能从当前小测外推。
