# N12 冻结版普通 Lanczos 首轮任务

2026-10-01 11:25:17（北京时间）提交的 Job **3058** 在26秒后因原输入目录中的基底文件已不存在而失败，尚未进入求谱。失败现场保留。**当前重新提交的任务为 Job 3059，详见 [retry2/README.md](retry2/README.md)**；以下保留首次配置的历史说明。

- 指定机器：`example-node-1536-0`，1.5 TB节点独占，96物理核，BLAS=1。
- 资源：1450G内存申请，1350GiB进程/可用cgroup采样保护，3天时限。
- 版本：`Zhou_v0.0.3-freeze` / `541543104f00677adcaebbd1adfd61806df92130`。
- 求谱入口及两份helper从冻结Git对象逐字节导出；实际包复用N11已验生产包，完整Julia源码树SHA为`5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`。
- 求解器：普通KrylovKit Lanczos，没有启用LockedLanczos。
- 模型：N=12，Ne=24，U=1，g=0.9753477137817606，tol=1e-8。
- **g仅为已测N11点对应的N12起始点，不是已调好的N12 g-star。**
- 每块请求10个低态；允许求解器在边界多返回态。

| sA,sB,L | 独立计数维数 |
|---|---:|
| 0,0,0 | 10,806,640 |
| 0,0,1 | 32,155,445 |
| 0,0,2 | 53,036,905 |
| 0,1,1 | 55,612,834 |

本次只覆盖这四块，不是N12全18块或完整KK/OPE计算。冻结runner的总覆盖表可能显示其余14块缺失，这是有意的范围选择；新增验收器只对上述四块检查维数、态数、SHA、范数、H/C2残差和正交性。

## 输入复用

复用原包独立生成的N12完整段基底：
`/nfs/work/researcher/ZhouN12OriginalEPYC_20260926/checkpoints/n12_segments/segment_spaces.ckpt`

原payload大小49,340,348,110字节，SHA256为`ed245f1c01a174397aaaddfb1e1b321656d8f18a240ff708f957aa4cdcb44df8`。已有独立验证记录确认25个段扇区及三组重数32482/54839/28257。

作业内重新校验原payload SHA、完整基底及源码身份，再在新的输出目录创建冻结runner所需的schema封装，并写入导入来源收据；不改变任何基向量，不覆盖原payload或伪造其历史SHA。

## 输出与运行阶段

远端根目录：`/nfs/work/researcher/ZhouN12FreezePilot_20261001`。

输出检查点：`checkpoints/n12_g0p9753477137817606_k10/`。

依次运行：导入基底 → 冻结runner求谱并保存H/C2诊断 → 四块独立验收。每个已完成本征系统及结果原子保存；同一输出目录加独占锁。中断在本征迭代内部时，不承诺保留活动Krylov空间。

日志：`results/slurm-3058.out`、`results/slurm-3058.err`；分阶段内存采样位于同目录。最终验收通过才生成`selected_pilot_audit.toml`。

## 提交预检与收据

- 本地Julia语法检查通过。
- 远端全部9个部署文件SHA、bash语法及Python语法通过。
- 远端metadata-only预检核对完整包源码SHA、冻结runner/helper SHA、N12的C2相位系数+0.5。
- 提交前没有重复的N12活动作业，Xeon节点空闲。
- `receipts/first_submission.txt`保存job ID、UTC时间、脚本及部署清单SHA。
- `receipts/job-3058-initial.txt`保存初始Slurm资源和排队回执。

读取历史容量证据发现Job3030已完成N12最大(1,1,2)组合的H/C2构造及单次作用，GNU time记录21:10:31、峰值512,375,108 KiB（约488.64GiB）、退出0。它没有求谱，只作为此次资源规划的证据；不能当成本任务的物理验收。

本次不创建自动监控，不持续轮询，不取消或修改其他作业。
