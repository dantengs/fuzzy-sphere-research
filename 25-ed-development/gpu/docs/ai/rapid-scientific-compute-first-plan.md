# 科学计算快速上手优先计划

日期：2026-09-10  
状态：M1 已于 2026-09-10 完成；用户随后明确授权提前尝试 N=6/N=7，已完成受限扩展和实测

## 第一要义

本项目首先必须是一个**能做真实科学计算、能快速得到结果的程序**。

开发决策以缩短 time-to-first-result 为中心：用户应当不需要理解内部合同、
证据格式或 GPU 存储细节，只需运行一条命令，便能得到真实 O(5) 模型的
能谱结果、基本可信度指标和明确的输出文件。

正确性仍是底线，但采用最小充分验证，不再把完整证据工程放在计算能力之前。

## 首个可交付版本

完成记录：命令 `./scripts/run_o5_quick.ps1 -N 4 -Sectors all -Nev 8 -Backend cuda`
已实际生成七个 O(5) sector、每个八态的能谱。最终复核结果位于
`results/quick/20260910T032613918Z`；56 个能量全部有限并按升序输出，最大相对
残差为 `3.1477430035362073e-9`，无 backend fallback。独立 dense 对角化逐 sector
复核的最大能量差不超过 `1.3e-14`。CUDA 使用已验收的 block-size-8
BlockLanczos/cuSPARSE 路径；N=4 CPU 参考使用完整 dense symmetric 对角化。

目标调用界面：

```powershell
.\scripts\run_o5_quick.ps1 -N 4 -Sectors all -Nev 8 -Backend cuda
```

首个版本必须做到：

1. 构造真实 O(5) fuzzy-sphere Hamiltonian，而不是合成测试矩阵；
2. 默认使用仓库中已经能够工作的 CUDA eigensolver 路径；
3. 支持 N=4 的七个现有 sector，并允许用户只选一个 sector；
4. 输出每个 sector 的最低若干本征值、残差、收敛状态和运行时间；
5. 同时生成适合直接阅读的 `spectrum.csv` 和紧凑的 `summary.json`；
6. 失败时用一段清楚的错误信息说明缺少什么或在哪一步失败。

命令行参数保持少而稳定：

- `-N`：轨道数/问题规模；首版正式支持 N=4；
- `-Sectors`：`all` 或单个 sector tag；
- `-Nev`：需要的最低本征值数量；
- `-Backend`：首版默认 `cuda`，保留 `cpu` 作为小规模参考；
- `-Output`：可选输出目录。

## 构建顺序

### M1：可运行真实计算

- 复用现有 O(5) basis、Hamiltonian 和已工作的 eigensolver 代码；
- 新增薄入口 `scripts/o5_quick_compute.jl`；
- 新增用户入口 `scripts/run_o5_quick.ps1`；
- 跑通 N=4 七个 sector，产出实际能谱文件；
- 提供不超过一页的快速使用说明和一个可复制命令。

M1 的完成定义不是“测试通过”，而是仓库能实际生成一组 O(5) 能谱结果。

### M2：接入 half-CSC GPU matvec

- 将已验证的 resident half-CSC `H*x` 包装成 eigensolver 可调用的线性算子；
- 保持 M1 命令和输出格式不变，仅增加 `-Backend half_csc_cuda`；
- 用 N=4 实际能谱与 M1 CUDA/CPU 结果做最小一致性比较；
- 只有成功算出相同物理结果后，才考虑 N=6。

### M3：扩大可计算规模

- 在同一命令行入口上增加 N=6；
- 根据真实计算瓶颈决定是否实现 streamed tiling 或 host-Krylov；
- 每次扩展都必须先给出可用结果，再补充性能和稳定性分析。

提前执行记录：N=6 七个 sector 已在接受的 block-size-8 CUDA 路径上实际跑通；
N=7 仅跑通受限的 `00m` 八个低能态。当前 GPU 求解时间分别比可比 CPU
参考的四次成功 CUDA 试验分别慢约 `4.45--5.57x`（中位 `4.92x`）和
`4.32--5.07x`（中位 `4.54x`），因此下一阶段不应以更大 N 掩盖启动、构造、传输和
Krylov 粒度问题。

## 最小必要验证

快速计算默认只执行会阻止错误科学结果的检查：

- Hamiltonian 构造成功且维数、sector 与请求一致；
- 本征值有限、升序，并达到请求数量；
- 每个返回态报告 `||H v - E v||`；
- N=4 首次接入新 backend 时比较少量 CPU/GPU 本征值和残差；
- 任何 fallback 都必须在终端和结果文件中明确显示。

以下项目不再阻塞 M1：新的 JSON schema、receipt 图、完整 source manifest、
外部 PID 遥测、对抗性证据套件、多进程重复和形式化独立验收。它们只在结果
确有发布、复现或性能审计需求时进入可选 `audit` 工作流。

## 两种工作模式

- `quick`：默认模式。目标是尽快得到真实科学结果，只做最小正确性检查。
- `audit`：可选模式。用于论文数据冻结、性能结论或正式交接，可启用已有
  receipt、hash、telemetry 和重复性基础设施。

不得要求普通计算用户先运行 `audit` 才能使用 `quick`。

## 暂停项

在 M1 完成前，暂停：

- 新增或扩充 Phase 2 receipt/schema；
- 为合成 fixture 增加更多测试组合；
- N=9/N=10 推断、生产 eigencache、streamed tiling 和多 GPU；
- 与首个真实能谱无直接关系的性能调优；
- 重复撰写验证报告。

## 下一项唯一代码任务

保持 `run_o5_quick.ps1` 的调用和输出格式不变，先实现可复用的
prepared-operator/持久 Julia session，并分开记录 startup/JIT、Hamiltonian 构造、CSC
物化、H2D、Krylov、D2H、残差和清理时间。这一步验证重复计算的固定成本后，
再把 resident half-CSC matvec 以预分配、device-vector-in/device-vector-out 形式接入
eigensolver，并与 full-CSC CUDA 直接比较。
