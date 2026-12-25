# N12 冻结版普通 Lanczos 任务 3059

2026-10-01 11:28:59（北京时间）提交，Job **3059**，名称`ZhouN12FreezePilotR2`。

**完成更新（2026-10-02核查）：** 日志记录于北京时间2026-10-02 18:47:43结束，总墙钟31:18:44。四个指定块全部完成，分别保存10、11、10、10态，共41态；`selected_pilot_audit.toml`为`PASS_selected_four_blocks`。最大H残差9.7789023e-9，最大C2残差2.3925987e-8，最大正交性Frobenius误差2.2454101e-13。小型完成收据、谱表、阶段记录及日志已下载到`receipts/completion/`。Slurm job记录在查询时已清理，完成结论依据保存的阶段、验收及UTC_END日志。总覆盖摘要里的INCOMPLETE指全18块中的其余14块没有纳入此次任务，不是此次四块失败。N12调耦合、KK及OPE尚未由该作业完成。

- 指定`example-node-1536-0`独占；96物理核，BLAS=1，内存申请1450G，采样保护1350GiB，时限3天。
- `Zhou_v0.0.3-freeze`提交`541543104f00677adcaebbd1adfd61806df92130`，冻结求谱入口和helper逐字节不变，实际加载N11验收过的冻结包。
- N=12，Ne=24，U=1，g=0.9753477137817606；普通Lanczos，tol=1e-8；未启用LockedLanczos。
- 四个块`(sA,sB,L)=(0,0,0),(0,0,1),(0,0,2),(0,1,1)`，每块请求10态。
- **g是N12初始固定耦合点，未调成N12 g-star；本任务不是全18块或KK/OPE计算。**

## 基底复用与首次失败

首次3058在开跑时发现原EPYC基底目录已空，未执行求谱，日志与回执保留在上一级配置及原远端目录。未删除或覆盖任何失败现场。

重新采用仍在的`ZhouN12Resource_20260926`完整N12基底，payload SHA为`a1ab31fc8395bf0decb489d80e92e172d1c192b441e9115b7918f10ac6861576`，大小49,340,348,106字节。该基底已由Job3037的跨包兼容性证明核验，witness SHA为`a6ce9d3dfc9c32f5627c10fb95f8697de4708dd947772786f282ad659f7ce512`。

这份基底生成环境与冻结包仅有seg_operator和comp_operator两个源码文件不同；段基底构造代码及相关类型相同，原目标包已有成功反序列化/完整性验收。此次只复用其完整基底，求谱仍用冻结包的算符实现；没有启用分片算符版本。

在新任务自己的`inputs/`目录建立了payload硬链接并复制SHA及witness，以保护输入不受原路径被移除影响；不修改共享payload字节。作业启动后重新核对完整payload SHA、witness SHA、来源与目标代码身份、25个段扇区和三组重数，再创建新的schema封装与导入来源记录。

## 路径与验收

远端根目录：`/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2`。

检查点：`checkpoints/n12_g0p9753477137817606_k10/`。

日志：`results/slurm-3059.out`、`results/slurm-3059.err`。每阶段保存内存采样。完成时另外核查指定四块维数、至少10态、输入SHA、H/C2残差、范数和正交性，生成`selected_pilot_audit.toml`；提交成功不等于物理验收通过。

冻结runner仍可能在其全18块覆盖表中显示其余14块缺失，这是预定范围。局部本征迭代中断不保证保存Krylov空间，已原子保存的完整块可续用。

`profile.json`为配置，`code/deployment.sha256`为部署清单，`receipts/`为提交及初始状态证据。预检已覆盖真实运行包、冻结入口/helper哈希、输入大小/sidecar/witness、Julia/bash/Python语法。完整50GB输入SHA和反序列化在计算节点执行。

仅在提交和启动阶段核验，不创建自动监控、不持续轮询。
