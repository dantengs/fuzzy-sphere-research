# o5_v0.0.6：低能谱、未投影 OPE 与 Linux 资源实测

本版承接 o5_v0.0.5。当前计算目标是 N=10、L=0,1,2,3 的低能态，以及旧口径的未投影 λφφS、λφφT₂ 和 S′ 候选；不是整个 Hilbert 空间的全谱。

## 物理口径

- 六味费米子微观实现，五味为 O(5) vector，一味为 singlet；目标是普通 O(5) vector CFT，而非四味 DQCP 的 g 扫描。
- Ne=Norb=N，R²=N，H=Hdensity−U₁ Hgradient+h₁ Nscalar。
- U₁=0.197，h₁=−0.0985，引用 v0.0.4 的耦合审计及其 SHA。该点来自 N=6/7 的有目标网格调优；尚未宣称通过 N=10 临界性验收。
- 每个 L 计算 q=(0,0),p=0；q=(1,0),p=1；q=(2,0),p=0 三个扇区。每块请求 24 个态及 8 个保护态，依据实际收敛及能量簇闭合验收。
- 当前直接分块是轨道 L、内部 Cartan 荷与 vector 数奇偶性，尚非每个 SO(5) 不可约表示的完整预分块。对简并能量簇对角化内部 C₂，并验证旋转后 H 与 C₂ 残差。原始 OPE 所需 singlet/vector/T₂ 的 C₂ 为 0/2/5。

## 运行及内存

`serial_controller.py` 严格串行：每块先独立 Julia 进程求 H 谱、保存实际基底和 V/HV、退出；再独立进程施加 C₂、标记态、保存并退出。L=0 三块完成后插入两次 OPE 进程，然后继续 L=1,2,3。进程完全结束后才启动下一个，控制器不加载大型态数组。

沿用 v0.0.2/v0.0.4 的三段基底剪枝、prepared action、线程作用和修复的 BlockLanczos；新增缓存矩形耦合算符，保留实际源/目标基底，验证 graded 符号和正反矩阵元。主流程未换成 LockedLanczos；后者的拟合调优在独立任务中进行。

生产资源计划：EPYC9755、64 个物理核、BLAS 单线程、Slurm 300 GiB、进程采样保护 270 GiB、48 小时总时限、每阶段 6 小时上限。270 GiB 是保护阈值，不是内存实测值。每进程使用 Linux wait4 的 CPU 时间和峰值 RSS，并保存 /proc 采样；平均忙核数=CPU秒/墙钟秒，核利用率再除以64。Slurm cgroup 提供另外的硬内存限制。

## OPE 定义

O⁺=Σm(c†₊e₁,m cₛ,m+c†ₛ,m c₋e₁,m)/(N√(4π))。

λφφS=|〈φ|O⁺|S〉/〈φ|O⁺|0〉|。

λφφT₂=|〈T₂|O⁺|φ〉/〈φ|O⁺|0〉|/√2。

两个比值必须绑定同一个已保存 φ 态的文件哈希和索引。S′ 记录第三个 singlet 及第四个 partner 的能量、矩阵元比值，不视为已投影或已认证的共形初级态。本轮不计算 K†K 投影。

## 验证与复现

- `observables_222_tests.jl`：独立六味参考的 H/C₂/矩形算符/OPE 校验。
- `test_cached_rectangular.jl`：24 种情形，8538 个 mat9j（含负零）逐位匹配，作用误差为零；另有 N=10 所需 CG 域的审计。
- `local_smoke/integration_check.toml`：N=4 L=0 开发集成，fresh H 验证保存 HV 的旋转误差≤7.64e−15；λS=0.245221567713714、λT₂=0.795614731706937，与独立参考一致。这不是性能基准。
- `test_serial_controller.py`：收据、恢复、亲和性及 Linux 子进程资源统计测试。Linux 专属测试必须在 Linux 实跑。
- `package_cluster.py` 只生成独立部署压缩包和 Slurm 脚本；Linux N=4 的 12 块、两次 OPE 及 26 个进程资源收据通过 `verify_preflight.py` 后，生产作业的 afterok 依赖才放行。
- `deployment/latest.json` 记录具体发布目录；提交后另保存 job ID 和队列状态。运行中的结果以远端 controller.json、阶段收据和 summary.json 为准。

恢复仅接受配置、代码、态文件哈希均匹配的完整阶段。若窗口不足、残差超限或进程失败，保留收据并停止，不自动覆盖输出。

## 本轮提交状态

最终代码包 `/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e`。生产作业 **3077**（EPYC9755，64 物理核）依赖 **3078** 的成功退出。预检 3078 在 EPYC7j13 上运行，已观察到首个 N=4 neutral L0 求解及保存完成；尚不代表全部预检或 N=10 测算完成。

第一次预检 3076 在导入阶段发现共享缓存缺 TupleTools，没有开始数值求解。随后把已验证的本地包源码缓存复制到本轮私有 depot，保持 Manifest 与科学代码不变，并以新的输出目录 `results_n4_retry1` 重跑。最终控制器的 12 项测试已在 Linux 全部通过。生产作业没有重复提交；其依赖已更新为 `afterok:3078`。

当前 Git 中的打包工具补充了包源码缓存打包及预检环境准备；本轮实际已提交脚本及原始源码校验表保留于 `deployment/O5LowLRawOPE_v006_20261006_e55af00e/`。源码包校验和与具体任务编号见 `deployment/submission.json`。
