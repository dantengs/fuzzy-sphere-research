# o5_v0.0.2：原生 SO3lver 的 2+2+2 分段实现

本版本接续 `o5_v0.0.1`（父提交 `6ebe36d5286a1c466aafb303cf84ac45a5ae25b0`），在独立分支 `o5_v0.0.2` 开发。冻结的 `Zhou_v0.0.3-freeze` 不修改。

## 物理对象与分块范围

计算的是微观六味费米子 O(5) vector model，单粒子内部表示为 `5 + 1`，不是把费米子 Fock 空间替换成玻色标量 Fock 空间。示例均取 `Ne=Norb=n`，轨道自旋 `(n-1)/2`；`U1=0.197, h1=-0.0985` 仅作算法验证，不表示已确定临界点。

三段为 `A=(+e1,-e1)`、`B=(+e2,-e2)`、`C=(零权 vector, singlet)`。先在每段求轨道角动量多重态，再用 SO(3) Clebsch–Gordan 系数耦合。保留所有满足粒子数的段间组合及 pair transfer。

**当前精确固定的是 `(L,Q1,Q2,p)`，其中 `p=Nvector mod 2`；没有预先固定完整 SO(5) 不可约表示 R。** 两味分段也没有假设各段具有额外的内部 SU(2) 对称性。`Q1=Q2=0` 包含多个 SO(5) 表示的零权态，不能叫作 singlet 子空间。旧版纯 singlet 维数 5/22 与新版中性 `L=0` 维数 20/284 不是同一扇区。

独立整数 character 计数给出：

| n | 中性偶宇称 M=0 Fock 维数 | 精确 L=0 的维数 |
|---|---:|---:|
| 3 | 18 | 4 |
| 4 | 142 | 20 |
| 6 | 8772 | 284 |
| 8 | 822516 | 10442 |

右列从一开始以分段耦合方式构造；生产路径不建立左列的整体 Fock 基底或投影矩阵。该维数收益来自精确 L 分块，不能据此声称已经取得完整 SO(5) 分块的收益。

## 模型和内核

`model_222.jl` 实现正规序的一体项和两体项；两体相对角动量仅需 `r=0,1`。标量角动量张量的各 rank 系数由小型算符单项式投影得到，并在每次构建时逐项重构校验。此步骤不拟合多体能量或多体 Fock 矩阵。

`basis_222.jl` 只使用真实守恒量，允许各段粒子数变化；中性 A/B 共享相同局域基底和算符。`runtime/` 使用 FuzzifiED 2.0.1 原生库，以及 Zhou v0.0.3 的目标通道独占 matvec 和受限并发组装补丁。运行环境、补丁前后哈希与版本见 `runtime/README.md`、`runtime/source_provenance.json`。

`prepared_action.jl` 一次解析目标/来源通道、角动量索引和 9j 系数，共享局域矩阵，折叠 1×1 因子，再用复用工作区做 tensor contraction。它不生成完整 Kronecker 矩阵。原地 `mul!` 在已测 n=4/6 上零分配；接口使用内部 scratch，不能并发重入。

小块提供完整稠密谱校验。迭代求解使用真正的 block Lanczos：单向量 Lanczos 的小残差不能证明精确简并态数目正确。block 结果仍需对照完整小块谱或其他独立证据；有限 block size 本身不保证任意更大系统的全部简并重数。

## 运行与验证

Windows 使用现有 Julia 1.11.7 和缓存依赖，不安装或修改全局环境：

```powershell
& ./o5_v0.0.2/runtime/run_julia.ps1 ./o5_v0.0.2/runtime/smoke.jl
& ./o5_v0.0.2/runtime/run_julia.ps1 ./o5_v0.0.2/model_222_tests.jl 3 4 6
& ./o5_v0.0.2/runtime/run_julia.ps1 ./o5_v0.0.2/prepared_action_tests.jl
& ./o5_v0.0.2/runtime/run_julia.ps1 ./o5_v0.0.2/validate_native.jl
& ./o5_v0.0.2/runtime/run_julia.ps1 ./o5_v0.0.2/oracle/audit_nonzero_sectors.jl
python ./o5_v0.0.2/count_dimensions.py
```

例如计算 n=6 最低 12 态，显式选择迭代模式：

```powershell
& ./o5_v0.0.2/runtime/run_julia.ps1 ./o5_v0.0.2/run_so3lver.jl ./o5_v0.0.2/results/example.toml 6 0 0 0 0 12 krylov 1 16 prepared 64
```

`benchmark_native.jl` 运行相同块的三次热运行计时；`benchmark_isolated.jl output.toml 6 legacy` / `prepared` 分别测新进程内存；`bounded_probe.py` 是限时 300 秒的 n=8 算符规模探测。

完整参数见 `run_so3lver.jl` 的 usage。`dense` 限制在 1000 维以下；本版本本地 runner 限制在 `3<=n<=8`。TOML 结果包含实际线程数、逐阶段分配量/时间、进程 RSS、算符图对象大小、原始 H 残差和正交性，以及结果文件 SHA256。

`oracle/` 的独立六味 Fock 校验直接读取 `models/O5Vector/src/O5Vector.jl` 原始密度/Laplacian 模型；n=6 使用原始 H 的低能谱及 L²/C² 标签，不加入 L² 惩罚项。

性能结论与已知限制见 `RESULTS.md`。分配字节是计算过程中累计申请量，不是同时存活内存；对象 `summarysize` 不等于进程 RSS。冷启动 Julia/JIT 与热运行分别记录，不能拿不同语言、不同物理扇区或不同预热状态直接计算加速比。
