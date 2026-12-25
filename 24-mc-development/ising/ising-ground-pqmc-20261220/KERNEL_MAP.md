# 标准基态 PQMC 源码组件索引

仅提供源码事实；不包含历史物理结果、新实验参数或验收阈值。路径均相对工作区 `E:/research/DQCP_PQMC`。下文 `I/` 指 `.worktrees/ising-mc-pqmc/experiments/ising_mc_benchmark/`；只需读取指定源码段，不读取其运行产物。

| 组件 | 准确位置 | 已有内容与适配边界 |
|---|---|---|
| 逐时间片 pCN/Metropolis | `dqcp_v2/sampler.py:296–335`，`SlicePCNSampler._local_python` | 每片产生高斯先验可逆提议（309–311），构造候选单片传播子（312），由未动的左历史与当前右标架计算接受比，接受后更新该片及右标架（328–334）。**323–327 的平方行列式及人工桥混合是 SO5 目标，不能原样用于 Ising。** |
| 左右标架复用 | `dqcp_v2/sampler.py:265–294`，`_backward_histories`；`:134–146`，`_advance_slice` | 反向共轭传播生成左 QR 历史；每片推进右占据标架并累计对数体积。桥分支是可分离的模型/采样设计，不是一般 QR 恒等式的组成部分。 |
| 通用 QR 与等时密度矩阵 | `dqcp_v2/stabilization.py:29–67`，`_qr_history`、`qr_transport`；`:164–193`，`_cut_greens_from_history` | 前者存正交标架、三角因子与 `log|det R|`；后者形成 `L†R` 并通过线性求解计算 `R(L†R)⁻¹L†`。这几段接受一般复矩阵，没有利用 SO5 的 J 恒等式。其对数体积接口只保存模，**不保存行列式相位**。 |
| 复重叠与 QR 相位恢复 | `I/convergence.py:47–65`，`stabilized` | 每个裸 Slater 列分别 QR；`slogdet(R)` 的相位与对数模分别累计（54–57），左因子取共轭后与右因子组合（59–64），先恢复裸矩阵元再混合试探列。现有输入组织为两组半路径、多裸态；可参考其相位代数，不能假设已是单基态逐片接口。 |
| 同模型重叠和 H 矩阵元 | `I/physics.py:82–102`，`measure` | 对重叠作 SVD，以余子式/外积计算未归一化重叠 g 与原 Hamiltonian 插入 k，保留 SVD 相位，不除奇异值。可供单对 Slater 的局域能量 `k/g` 接口适配；该比值在 g=0 时无定义。**当前函数返回 g,k，本身不是现成的单基态局域能量 API。** |
| 同模型 Hamiltonian 与 HS 输入 | `I/physics.py:7–20`，`projectors`；`:38–61`，`channels` | 两味 Ising 的赝势张量与辅助场通道；`measure` 的二体收缩使用这些 `pairs`。不需要把 SO5 的相互作用或味结构替换进来。 |

不可直接迁移的 SO5 假设：

- `dqcp_standalone/docs/physics.md:7,19–21,46–55,78–79`：四味、半填充、互补试探态，以及由模型推导的 `|det D_up|²` 正权重和 J 伪酉双自旋关系。
- `dqcp_v2/sampler.py:22–39` 默认权重为 `2 log|det|`；`so5_sphere_qmc/mala.py:81–88` 同样把平方模写入目标。复制通用提议/接受结构不意味着这些权重公式成立。
- `dqcp_v2/stabilization.py:230–236` 的 `dual_green`、`so5_sphere_qmc/afqmc.py:267–272` 的另一自旋密度重建、`dqcp_standalone/backend/greens.cpp:1–3` 标明的专用 Green 路线，依赖上述 J 结构。`so5_sphere_qmc/afqmc.py:1–21` 的无有限场裸行列式节点结论也不能转授给当前 Ising。

这些定位不构成采样目标非负性、收敛性或数值精度的新证明；通用代数与模型特定公式的边界如表所列。未运行测试，未改动任何源文件。
