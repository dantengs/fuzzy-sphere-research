# Exact-L 重构研究：固定基线

日期：2026-09-20。用户要求先固定当前代码和结果，再由 GPT-6-astra / medium 子智能体调研；本轮不修改生产算法、不安装依赖、不提交或取消计算。

## 代码
- 工作树：kimi-ds-gemini；分支 codex/fuzzy-sphere-v0.7.0-gemini-gpt。
- Git 基点：286e2ac906b51473782d7495175ee61068c9872f；当前未提交修改和未跟踪文件均已复制，不能把基点提交当作归档全部内容。
- source/：完整工作树内容（排除 .git 指针），包括本地 results。
- source.tar.gz SHA256：c274b82bfbed033b246d0beb028d7ead50a3c232238c8995d797cee4e40fa392。
- source.sha256：逐文件清单，复制后逐项核验 mismatch=0。
- git-status.txt、working-tree.patch：辅助来源记录；源码归档为完整内容依据。

## 集群结果
- 复制时间：2026-09-20 11:41:11–11:41:12 UTC。
- 远端独立结果目录：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/exact_l_astra_research_20260920_193920_results。
- 保存251个文件、805834211字节；包括q11旧参考完整本征矢和refinement证据，副本文件设为只读。
- 本地 evidence/ 包含运行日志、分支TOML、表格、资源记录和capture.json；大体积jls保留在远端独立副本，其SHA见capture.json。
- 本地结果元数据压缩包SHA256：dc7936cd25107546b8483059e5e3285a1356687bf8e604be80dd7e061a39719e，下载后已核对。
- 2578、2584、2595在复制时仍运行。此为某一时间段的已完成分支和实时日志快照，不代表任务最终结果，不停止原作业。
- q11旧八扇区导出完成321主态；exact-L总验收未通过。必须区分passed、not_passed和构造前内存门拒绝。

## 研究分工
1. astra_solver_research：成熟求解器、接入接口和保简并方案 → reports/01_solver_research.md。
2. astra_memory_decomposition：数据生命周期、按需存储、正确问题拆分、任务×核分层并行 → reports/02_memory_decomposition.md。
3. astra_pipeline_parallelism：流程级并行、独立扇区队列、计时/强扩展试验 → reports/03_pipeline_parallelism.md。

三名均 GPT-6-astra，中等推理强度，读取冻结source，只写各自研究报告。主控交叉核对后写汇总，不把文档方案当已实现或已测性能。

## 后续工作原则
先查现成工具及适用边界，再选择适配；只有明确缺口才自研。保留exact-L物理主线和旧结果基准。性能结论必须以同问题、同精度、同硬件的计时与RSS证据支持。正确对称子空间可以独立求谱；Hamiltonian内部耦合块不能未经证明拆成独立物理问题。256核是否有效必须测量，不能从CPU申请数推断。