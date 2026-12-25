# 模糊球 ED · FuzzifiED 与 SO(3)lver

Zhou 系列是本地开发分支。v0.0.1 到 v0.0.3 的内部根名沿用 Zhou_v0.0.1。按提交时间排列，部分分支并行推进。

[返回总目录](../README.md) · [致谢与引用](../ACKNOWLEDGMENTS.md) · [归档约定](../ARCHIVE.md)

| 日期或阶段起点（北京时间） | 版本与文件夹 | 代码入口 | 文件数 | 说明 |
|---|---|---|---:|---|
| 2026-09-23 | [上游 FuzzifiED 2.0.1 源码与示例](20260923-0000-upstream/) | [FuzzifiED.jl/src/](20260923-0000-upstream/FuzzifiED.jl/src/) | 99 | 按本地对照归组，0000 作为基线排序标记。 |
| 2026-09-23 19:00:43 | [ZhouSegMem_v0.0.1 · 独有源码](20260923-190043-ZhouSegMem_v0.0.1/) | [Zhou_v0.0.1/scripts/benchmark_so5_dqcp.jl](20260923-190043-ZhouSegMem_v0.0.1/Zhou_v0.0.1/scripts/benchmark_so5_dqcp.jl) | 3 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-23 19:39:52 | [ZhouStageCap_v0.0.1 · 独有源码](20260923-193952-ZhouStageCap_v0.0.1/) | [Zhou_v0.0.1/scripts/verify_so5_n8_l2_results.py](20260923-193952-ZhouStageCap_v0.0.1/Zhou_v0.0.1/scripts/verify_so5_n8_l2_results.py) | 3 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-23 19:42:25 | [通道作用与装配并行上限](20260923-194225-Zhou_v0.0.2/) | [Zhou_v0.0.1/scripts/](20260923-194225-Zhou_v0.0.2/Zhou_v0.0.1/scripts/) | 48 |  |
| 2026-09-23 19:57:07 | [原始库对照，Ising 与 SO(5)](20260923-195707-Zhou_v0.0.1/) | [Zhou_v0.0.1/scripts/run_ising.jl](20260923-195707-Zhou_v0.0.1/Zhou_v0.0.1/scripts/run_ising.jl) | 19 |  |
| 2026-09-23 22:38:12 | [zhou-n10-resume · 独有源码](20260923-223812-zhou-n10-resume/) | [Zhou_v0.0.1/scripts/run_so5_resume.jl](20260923-223812-zhou-n10-resume/Zhou_v0.0.1/scripts/run_so5_resume.jl) | 3 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 00:17:35 | [分段算符、扫描与测试](20260924-001735-Zhou_v0.0.3/) | [Zhou_v0.0.1/scripts/](20260924-001735-Zhou_v0.0.3/Zhou_v0.0.1/scripts/) | 92 |  |
| 2026-09-24 00:42:19 | [zhou-n10-epyc · 独有源码](20260924-004219-zhou-n10-epyc/) | [Zhou_v0.0.1/scripts/compare_so5_n10_epyc_xeon.py](20260924-004219-zhou-n10-epyc/Zhou_v0.0.1/scripts/compare_so5_n10_epyc_xeon.py) | 5 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 02:20:02 | [n10-ope-all-channels · 独有源码](20260924-022002-n10-ope-all-channels/) | [Zhou_v0.0.1/ope_backend/half_n10_blocks.sbatch](20260924-022002-n10-ope-all-channels/Zhou_v0.0.1/ope_backend/half_n10_blocks.sbatch) | 20 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 02:52:13 | [zhou-l3 · 独有源码](20260924-025213-zhou-l3/) | [Zhou_v0.0.1/l3/audit_l3.py](20260924-025213-zhou-l3/Zhou_v0.0.1/l3/audit_l3.py) | 12 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 03:10:16 | [zhou-kk-backend · 独有源码](20260924-031016-zhou-kk-backend/) | [Zhou_v0.0.1/kk_backend/audit_global_frontier.jl](20260924-031016-zhou-kk-backend/Zhou_v0.0.1/kk_backend/audit_global_frontier.jl) | 61 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 05:27:23 | [zhou-n11-start · 独有源码](20260924-052723-zhou-n11-start/) | [Zhou_v0.0.1/scripts/audit_so5_n11_anchors.py](20260924-052723-zhou-n11-start/Zhou_v0.0.1/scripts/audit_so5_n11_anchors.py) | 11 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 12:04:44 | [zhou-n10-tensor-ope · 独有源码](20260924-120444-zhou-n10-tensor-ope/) | [ope_tensor_zhou/four_flavor_n4_oracle.jl](20260924-120444-zhou-n10-tensor-ope/ope_tensor_zhou/four_flavor_n4_oracle.jl) | 14 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 12:04:50 | [n10-singlet-insertion · 独有源码](20260924-120450-n10-singlet-insertion/) | [Zhou_v0.0.1/ope_backend/singlet_insertion/audit_stt_cross_channel.py](20260924-120450-n10-singlet-insertion/Zhou_v0.0.1/ope_backend/singlet_insertion/audit_stt_cross_channel.py) | 10 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 13:03:08 | [zhou-n11-epyc · 独有源码](20260924-130308-zhou-n11-epyc/) | [Zhou_v0.0.1/scripts/audit_so5_n11_anchors.py](20260924-130308-zhou-n11-epyc/Zhou_v0.0.1/scripts/audit_so5_n11_anchors.py) | 9 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 18:04:04 | [zhou-n11-tensor-ope · 独有源码](20260924-180404-zhou-n11-tensor-ope/) | [ope_tensor_n11/odd_n5_parity_matrix_gate.jl](20260924-180404-zhou-n11-tensor-ope/ope_tensor_n11/odd_n5_parity_matrix_gate.jl) | 9 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 18:13:10 | [n11-phi-ope · 独有源码](20260924-181310-n11-phi-ope/) | [ope_route/merge_n11_channels.py](20260924-181310-n11-phi-ope/ope_route/merge_n11_channels.py) | 24 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 18:15:10 | [n11-singlet-insertion · 独有源码](20260924-181510-n11-singlet-insertion/) | [Zhou_v0.0.1/ope_backend/n11_singlet_insertion/gate_n5_segment_exchange_vs_flavorX.jl](20260924-181510-n11-singlet-insertion/Zhou_v0.0.1/ope_backend/n11_singlet_insertion/gate_n5_segment_exchange_vs_flavorX.jl) | 13 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-24 18:53:26 | [zhou-n11-full-density-atlas · 独有源码](20260924-185326-zhou-n11-full-density-atlas/) | [Zhou_v0.0.1/ope_full_atlas/audit_n11_atlas.py](20260924-185326-zhou-n11-full-density-atlas/Zhou_v0.0.1/ope_full_atlas/audit_n11_atlas.py) | 5 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-26 22:06:06 | [n11-phase-memory · 独有源码](20260926-220606-n11-phase-memory/) | [phase_memory_n11/compare_c_against_ab.py](20260926-220606-n11-phase-memory/phase_memory_n11/compare_c_against_ab.py) | 12 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-27 11:05:51 | [n12-resource-preflight · 独有源码](20260927-110551-n12-resource-preflight/) | [Zhou_v0.0.1/scripts/compare_n12_pair_vectors.py](20260927-110551-n12-resource-preflight/Zhou_v0.0.1/scripts/compare_n12_pair_vectors.py) | 11 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-09-27 11:22:05 | [n12-original-capacity-audit · 独有源码](20260927-112205-n12-original-capacity-audit/) | [n12_original_epyc_20260926/monitor_fast.py](20260927-112205-n12-original-capacity-audit/n12_original_epyc_20260926/monitor_fast.py) | 12 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-10-06 01:48:11 | [锁定 Lanczos 与分段内存修复](20261006-014811-zhou_v0.0.4/) | [Zhou_v0.0.4/solver/lockedlanczos.jl](20261006-014811-zhou_v0.0.4/Zhou_v0.0.4/solver/lockedlanczos.jl) | 294 |  |
| 2026-10-10 19:02:39 | [n11-complete-kk-ope · 独有源码](20261010-190239-n11-complete-kk-ope/) | [n11_complete_20261010/audit/audit_new.py](20261010-190239-n11-complete-kk-ope/n11_complete_20261010/audit/audit_new.py) | 37 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
| 2026-10-10 23:18:57 | [扇区并行、耦合调谐和谱学](20261010-231857-zhou-v0.0.5/) | [Zhou_v0.0.5/physics/so5_g_scan.jl](20261010-231857-zhou-v0.0.5/Zhou_v0.0.5/physics/so5_g_scan.jl) | 171 |  |
| 2026-10-11 20:39:19 | [zhou-n11-cpu-opt · 独有源码](20261011-203919-zhou-n11-cpu-opt/) | [n11_cpu_opt_20261010/audit/audit_new.py](20261011-203919-zhou-n11-cpu-opt/n11_cpu_opt_20261010/audit/audit_new.py) | 41 | 仅保存其他阶段没有的文件版本，不能单独构建。 |
