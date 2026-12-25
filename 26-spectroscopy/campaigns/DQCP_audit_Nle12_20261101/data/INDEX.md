# N≤12 数据索引（2026-11-01）

字段说明见 `SCHEMA.md`。这里列每个 N 的来源；逐文件映射见 `../catalog/file_manifest.csv`，逐表比对结果见 `../compare/spectrum_final_vs_tcc.csv`。

| N | g* | α | 块内态数 | 去重能级 | Δ 上限 | KK 模式行 | fullQ 行 | 副本文件数 | 大小 |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0.8642902900 | 0.485024 | 770 | 499 | 10.20 | 639 | 1644 | 1255 | 52 MB |
| 6 | 0.8614354465 | 0.524529 | 1521 | 1044 | 11.08 | 1036 | 2386 | 3772 | 451 MB |
| 7 | 0.8715829719 | 0.556134 | 2658 | 1936 | 12.50 | 1600 | 2614 | 1292 | 243 MB |
| 8 | 0.8903705663 | 0.581074 | 3600 | 2624 | 11.32 | 2024 | 2790 | 2323 | 558 MB |
| 9 | 0.9149510000 | 0.600624 | 5400 | 3905 | 11.39 | 2814 | 2784 | 1583 | 754 MB |
| 10 | 0.9437000000 | 0.615780 | 2700 | 1988 | 10.68 | 1772 | 2733 | 2083 | 2032 MB |
| 11 | 0.9753477138 | 0.627464 | 2160 | 1602 | 10.48 | 1616 | 2788 | 624 | 3909 MB |
| 12 | 1.0092383458 | 0.636311 | 496 | 496 | 8.64 | 411 | 902 | 1276 | 99 MB |
| 3 | — | — | — | — | — | — | — | 42 | 1 MB |
| 4 | — | — | — | — | — | — | — | 1639 | 15 MB |
| multi | — | — | — | — | — | — | — | 3073 | 1446 MB |

## N = 3

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 1 | 0.0 MB |
| beta / v0.3.x | other 3 | 0.0 MB |
| blindpd / blind_v0.3.0_20261021_tables | other 1 | 0.0 MB |
| cluster_only / fuzzy_sphere_cpu_refactor_20260914 | cluster_only 11 | 0.1 MB |
| dmrg / dqcp_dmrg | other 21, ope 3 | 0.9 MB |
| tcc_branch / t4_operator | other 1 | 0.0 MB |
| zhou / v0.0.1x_expts | other 1 | 0.0 MB |

## N = 4

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 152, calib 29 | 0.4 MB |
| beta / v0.3.x | other 19 | 0.0 MB |
| cluster_only / Tcc_N9_L4_Recompute_20261012 | cluster_only 5 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_j5_v0115_2026101 | cluster_only 80 | 0.5 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_t4ope_20261015 | cluster_only 3 | 0.0 MB |
| cluster_only / Zhou004_N12Resume3064_20261006 | cluster_only 12 | 0.0 MB |
| cluster_only / Zhou005_N11CPUOpt_20261010 | cluster_only 61 | 1.9 MB |
| cluster_only / Zhou005_N11Complete_20261010 | cluster_only 15 | 0.6 MB |
| cluster_only / Zhou005_N12Gstar_20261008 | cluster_only 2 | 0.0 MB |
| cluster_only / ZhouN12KKOPE_20261002 | cluster_only 152 | 0.3 MB |
| cluster_only / ZhouN12KKOPE_20261002_cpu | cluster_only 162 | 0.3 MB |
| cluster_only / ZhouN12OriginalBaseline_20260926 | cluster_only 1 | 0.0 MB |
| cluster_only / ZhouN12OriginalEPYC_20260926 | cluster_only 4 | 0.0 MB |
| cluster_only / ZhouOPE_v003_20260924 | cluster_only 14 | 0.7 MB |
| cluster_only / ZhouTensorOPE_v003_20260924 | cluster_only 5 | 0.0 MB |
| cluster_only / Zhou_v0.0.3_kk_backend_20260924 | cluster_only 4 | 0.0 MB |
| cluster_only / alpha_0.1.0_memory | cluster_only 3 | 0.0 MB |
| cluster_only / fuzzy_sphere_cpu_refactor_20260914 | cluster_only 2 | 0.0 MB |
| cluster_only / fuzzy_sphere_so5_dqcp_20260830 | cluster_only 72 | 0.2 MB |
| dmrg / dqcp_dmrg | other 42, ope 4, spectrum 1 | 2.9 MB |
| exact_l / rbm | other 3 | 0.1 MB |
| kimi / kimi | other 29, calib 3 | 0.1 MB |
| kproj_atlas / SO5DQCP_opt | other 1 | 0.0 MB |
| kproj_atlas / legacy_reproduction | spectrum 20, other 13, kk 8, ope 7 | 0.2 MB |
| tcc / v0.1.x_review | other 1 | 0.0 MB |
| tcc_branch / t4_operator | other 22 | 0.1 MB |
| zhou / v0.0.1x_expts | other 6 | 0.1 MB |
| zhou / v0.0.3-4_N12_early | other 141, kk 73, ope 20, spectrum 15, calib 1 | 0.5 MB |
| zhou / v0.0.3_N11 | kk 10, other 9 | 0.0 MB |
| zhou / v0.0.4 | other 14 | 0.0 MB |
| zhou / v0.0.5_N11complete | other 29, kk 14, spectrum 2 | 2.3 MB |
| zhou / v0.0.5_N11cpuopt | other 41, kk 18, spectrum 6 | 2.2 MB |
| zhou / v0.0.5_N12extended | other 73, kk 14, calib 5, spectrum 2 | 1.0 MB |
| zhou / v0.0.5_N12gstar | other 122, kk 41, ope 15, spectrum 7, calib 1 | 0.4 MB |
| zhou_ope / ope_routes | other 8, parity 1 | 0.2 MB |

## N = 5

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 1 | 0.0 MB |
| beta / v0.3.x | other 1 | 0.0 MB |
| cluster_only / Tcc_XY_Missing_20261017 | cluster_only 3 | 0.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_cov_v0114 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_j5_v0115_2026101 | cluster_only 128 | 1.6 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_n12prep_regress_ | cluster_only 8 | 2.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_ope3_20261012 | cluster_only 6 | 0.2 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_ope3_test | cluster_only 12 | 0.3 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_20261013 | cluster_only 4 | 0.4 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_test | cluster_only 7 | 0.5 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_stfig5_T05b_2026 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_supp_v027_202610 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tableV_20261026 | cluster_only 3 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_test_v022 | cluster_only 10 | 0.2 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_fig3_m2_20261023 | cluster_only 14 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_ope3_20261012 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_singlets | cluster_only 3 | 0.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_st_supp_20261025 | cluster_only 5 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_t05b_20261026 | cluster_only 3 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_t4ope_20261015 | cluster_only 11 | 0.2 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_tableV_20261026 | cluster_only 15 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_xnode_20261014 | cluster_only 2 | 0.0 MB |
| dmrg / dqcp_dmrg | other 1 | 0.0 MB |
| exact_l / rbm | other 7, gscan 3, calib 2 | 0.0 MB |
| kproj_atlas / SO5DQCP_opt | other 1 | 0.0 MB |
| kproj_atlas / legacy_reproduction | kk 18, other 18, ope 9 | 0.1 MB |
| tcc / Nlt9_windows_v027 | other 598, kk 15, calib 5, spectrum 4 | 20.1 MB |
| tcc / blind_formal_inputs | kk 120, ope 4, calib 2, parity 2, other 1, spectrum 1 | 2.9 MB |
| tcc / blind_inputs | kk 72, other 4, ope 1 | 3.3 MB |
| tcc / bridge_download | parity 1 | 0.1 MB |
| tcc / cov_v0114_review | kk 5, calib 3, ope 3, spectrum 2, other 1 | 0.4 MB |
| tcc / v0.2.7_N12a_3888_snapshot | ope 3, kk 2, calib 1, spectrum 1 | 0.1 MB |
| tcc_audit / audit_copy | other 4, kk 1 | 3.7 MB |
| tcc_branch / t4_operator | other 10 | 0.1 MB |
| tcc_gscan / gscan | other 25, gscan 10, calib 2 | 0.4 MB |
| tcc_release / Nle10_corrected | other 19, ope 1 | 11.0 MB |
| tcc_release / Nle10_stable | other 8 | 3.0 MB |
| tcc_xy / xy | other 7, ope 4 | 1.3 MB |
| xnode / v0.0.x | other 3, calib 1 | 0.1 MB |
| zhou / v0.0.1x_expts | other 1 | 0.0 MB |
| zhou_analysis / spectrum_extrap | other 2 | 0.0 MB |
| zhou_ope / ope_routes | other 4, parity 2 | 0.0 MB |

## N = 6

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 52, calib 1 | 8.4 MB |
| beta / v0.3.x | other 25, calib 1 | 87.9 MB |
| cluster_only / LockedSO5Test_20261002 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_N9_L4_Recompute_20261012 | cluster_only 5 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_cov_v0114 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_j5_v0115_2026101 | cluster_only 128 | 2.2 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_ope3_20261012 | cluster_only 6 | 0.2 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_20261013 | cluster_only 4 | 1.3 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_stfig5_T05b_2026 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_supp_v027_202610 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tableV_20261026 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_fig3_m2_20261023 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_kkhelper_20261021 | cluster_only 39 | 0.4 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_singlets | cluster_only 3 | 0.4 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_t4ope_20261015 | cluster_only 8 | 0.5 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_tableV_20261026 | cluster_only 3 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_xnode_20261014 | cluster_only 2 | 0.0 MB |
| cluster_only / Zhou004_N12Resume3064_20261006 | cluster_only 12 | 0.0 MB |
| cluster_only / Zhou005_KKOPE_Perf_20261010 | cluster_only 4 | 0.1 MB |
| cluster_only / Zhou005_N11CPUOpt_20261010 | cluster_only 6 | 0.2 MB |
| cluster_only / Zhou005_N11Complete_20261010 | cluster_only 6 | 10.8 MB |
| cluster_only / Zhou005_N12Deeper_20261010 | cluster_only 4 | 0.1 MB |
| cluster_only / Zhou005_N12Extended_20261010 | cluster_only 274 | 2.3 MB |
| cluster_only / Zhou005_N12Gstar_20261008 | cluster_only 6 | 0.0 MB |
| cluster_only / ZhouN12KKOPE_20261002_cpu | cluster_only 5 | 0.0 MB |
| cluster_only / ZhouN12LockedTuning_20261002 | cluster_only 6 | 0.0 MB |
| cluster_only / ZhouN12OriginalBaseline_20260926 | cluster_only 1 | 0.0 MB |
| cluster_only / ZhouN12OriginalEPYC_20260926 | cluster_only 4 | 0.0 MB |
| cluster_only / ZhouOPE_v003_20260924 | cluster_only 8 | 0.7 MB |
| cluster_only / ZhouTensorOPE_v003_20260924 | cluster_only 1 | 0.0 MB |
| cluster_only / Zhou_v0.0.2_n22_20260923 | cluster_only 1 | 0.0 MB |
| cluster_only / Zhou_v0.0.3_kk_backend_20260924 | cluster_only 4 | 0.0 MB |
| cluster_only / Zhou_v0.0.4_N10LockedTune_20261003 | cluster_only 16 | 0.1 MB |
| cluster_only / alpha_0.1.0_memory | cluster_only 16 | 0.0 MB |
| cluster_only / exact_l_paper_benchmark_20260922 | cluster_only 1 | 0.0 MB |
| cluster_only / fuzzy_sphere_so5_dqcp_20260830 | cluster_only 213 | 2.3 MB |
| cluster_only / zhou_so5_n8_20260923 | cluster_only 1 | 0.0 MB |
| derived_analysis / misc | kk 12, other 6 | 9.0 MB |
| dmrg / dqcp_dmrg | other 113, ope 10, spectrum 1, calib 1 | 50.4 MB |
| exact_l / rbm | other 14, calib 5, gscan 1 | 0.1 MB |
| kimi / kimi | other 16, calib 4 | 1.2 MB |
| kproj_atlas / SO5DQCP_opt | other 107, kk 14, spectrum 1 | 4.5 MB |
| kproj_atlas / atlas_v6 | other 2, spectrum 1 | 0.2 MB |
| kproj_atlas / legacy_reproduction | other 39, kk 25, ope 10 | 0.6 MB |
| so5fock / v0.0.1 | other 1 | 0.0 MB |
| tcc / Nlt9_windows_v027 | other 632, kk 15, calib 5, spectrum 3 | 63.0 MB |
| tcc / blind_formal_inputs | kk 132, ope 4, calib 2, parity 2, other 1, spectrum 1 | 6.0 MB |
| tcc / blind_inputs | kk 72, other 4, ope 1 | 7.0 MB |
| tcc / cov_v0114_review | kk 5, calib 3, ope 3, spectrum 2, other 1 | 1.3 MB |
| tcc / v0.1.x_review | other 1 | 0.0 MB |
| tcc / v0.2.7_N12a_3888_snapshot | ope 3, kk 2, calib 1, spectrum 1 | 0.2 MB |
| tcc_audit / audit_copy | other 4, kk 1 | 7.8 MB |
| tcc_branch / t4_operator | other 63, spectrum 2, kk 1, calib 1 | 2.9 MB |
| tcc_gscan / gscan | other 7, gscan 6, calib 2 | 0.4 MB |
| tcc_release / Nle10_corrected | other 15, ope 1 | 13.2 MB |
| tcc_release / Nle10_stable | other 4 | 2.3 MB |
| tcc_xy / xy | other 6, ope 2 | 1.1 MB |
| zhou / v0.0.1x_expts | other 20 | 0.6 MB |
| zhou / v0.0.3-4_N12_early | other 32, spectrum 3, ope 1 | 0.3 MB |
| zhou / v0.0.3_N11 | kk 11, other 9 | 0.2 MB |
| zhou / v0.0.4 | other 86, kk 72 | 1.9 MB |
| zhou / v0.0.5 | other 301, kk 179, calib 5, spectrum 2 | 1.3 MB |
| zhou / v0.0.5_N11complete | other 27, kk 12, spectrum 2 | 52.5 MB |
| zhou / v0.0.5_N11cpuopt | other 51, kk 25, spectrum 9 | 96.7 MB |
| zhou / v0.0.5_N12deeper_3285 | other 95, kk 50, ope 14, spectrum 5 | 1.6 MB |
| zhou / v0.0.5_N12extended | other 56, kk 11, calib 1 | 2.8 MB |
| zhou / v0.0.5_N12gstar | other 221, kk 134, ope 37, spectrum 11, calib 3 | 2.2 MB |
| zhou_ope / ope_routes | other 7, parity 1 | 0.6 MB |
| zw / v0.0.x | other 7, kk 2 | 0.3 MB |

## N = 7

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 1 | 0.0 MB |
| beta / v0.3.x | other 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_cov_v0114 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_ope3_20261012 | cluster_only 6 | 0.3 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_20261013 | cluster_only 4 | 2.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_stfig5_T05b_2026 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_supp_v027_202610 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tableV_20261026 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_singlets | cluster_only 3 | 0.6 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_st_supp_20261025 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_t05b_20261026 | cluster_only 3 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_t4ope_20261015 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_xnode_20261014 | cluster_only 2 | 0.0 MB |
| cluster_only / fuzzy_sphere_so5_dqcp_20260830 | cluster_only 175 | 2.1 MB |
| kproj_atlas / SO5DQCP_opt | other 37, kk 1, spectrum 1 | 1.2 MB |
| kproj_atlas / atlas_v6 | other 2, spectrum 1 | 0.2 MB |
| kproj_atlas / legacy_reproduction | other 22, kk 9, ope 5 | 0.4 MB |
| tcc / Nlt9_windows_v027 | other 664, kk 14, calib 5, spectrum 4 | 162.8 MB |
| tcc / blind_formal_inputs | kk 129, ope 4, calib 2, parity 2, other 1, spectrum 1 | 14.4 MB |
| tcc / blind_inputs | kk 72, other 4, ope 1 | 7.8 MB |
| tcc / cov_v0114_review | kk 5, calib 3, ope 3, spectrum 2, other 1 | 1.9 MB |
| tcc / v0.2.7_N12a_3888_snapshot | ope 3, kk 2, calib 1, spectrum 1 | 0.4 MB |
| tcc_audit / audit_copy | other 4, kk 1 | 18.2 MB |
| tcc_branch / t4_operator | other 28 | 14.0 MB |
| tcc_gscan / gscan | gscan 7, other 5, calib 2 | 0.2 MB |
| tcc_release / Nle10_corrected | other 11, ope 1 | 14.5 MB |
| tcc_xy / xy | other 6, ope 2 | 1.1 MB |
| zhou / v0.0.1x_expts | other 9 | 0.3 MB |
| zhou_ope / ope_routes | parity 2 | 0.0 MB |
| zw / v0.0.x | other 6, kk 2 | 0.3 MB |

## N = 8

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 38, calib 5 | 0.2 MB |
| beta / v0.3.x | other 32, ope 1, calib 1 | 97.8 MB |
| cluster_only / Tcc_XY_Lean_20261028 | cluster_only 39 | 2.5 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_cov_v0114 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_cov_v0116_202610 | cluster_only 15 | 1.9 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_ope3_20261012 | cluster_only 6 | 0.3 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_20261013 | cluster_only 4 | 2.3 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_stfig5_T05b_2026 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_supp_v027_202610 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tableV_20261026 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_singlets | cluster_only 3 | 0.6 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_st_supp_20261025 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_t4ope_20261015 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_xnode_20261014 | cluster_only 2 | 0.0 MB |
| cluster_only / Zhou004_CPU_AB_20261005 | cluster_only 17 | 0.3 MB |
| cluster_only / Zhou_v005_ParallelTune_20261006 | cluster_only 192 | 0.5 MB |
| cluster_only / alpha_0.1.0_memory | cluster_only 86 | 0.4 MB |
| cluster_only / dqcp_dmrg | cluster_only 6 | 0.0 MB |
| cluster_only / fuzzy_sphere_cpu_refactor_20260914 | cluster_only 195 | 1.8 MB |
| cluster_only / fuzzy_sphere_so5_dqcp_20260830 | cluster_only 205 | 2.2 MB |
| dmrg / dqcp_dmrg | other 75, ope 4, spectrum 1 | 48.1 MB |
| exact_l / astra_research | other 217, calib 3, spectrum 1 | 2.9 MB |
| exact_l / rbm | other 2, gscan 1, calib 1 | 0.0 MB |
| kimi / kimi | calib 13 | 0.5 MB |
| kproj_atlas / SO5DQCP_opt | other 40, kk 1, spectrum 1 | 1.2 MB |
| kproj_atlas / atlas_v6 | other 2, spectrum 1 | 0.2 MB |
| kproj_atlas / legacy_reproduction | other 27, ope 12, kk 9 | 0.4 MB |
| so5fock / v0.0.1 | other 1 | 0.0 MB |
| tcc / Nlt9_windows_v027 | other 700, kk 13, calib 5, spectrum 5 | 279.9 MB |
| tcc / blind_formal_inputs | kk 129, ope 4, calib 2, parity 2, other 1, spectrum 1 | 24.3 MB |
| tcc / blind_inputs | kk 44, other 3, ope 1 | 5.6 MB |
| tcc / cov_v0114_review | kk 5, calib 3, ope 3, spectrum 2, other 1 | 2.0 MB |
| tcc / v0.2.7_N12a_3888_snapshot | ope 3, kk 2, calib 1, spectrum 1 | 0.5 MB |
| tcc_audit / audit_copy | other 4, kk 1 | 30.3 MB |
| tcc_branch / t4_operator | other 42 | 16.3 MB |
| tcc_gscan / gscan | gscan 7, other 4, calib 2 | 0.2 MB |
| tcc_release / Nle10_corrected | other 11, ope 1 | 19.0 MB |
| tcc_xy / xy | ope 1, other 1 | 0.6 MB |
| zhou / v0.0.1x_expts | other 6 | 10.1 MB |
| zhou / v0.0.4 | kk 26, other 4 | 4.2 MB |
| zhou / v0.0.5 | other 4, spectrum 1 | 0.1 MB |
| zw / v0.0.x | other 7, kk 2 | 0.4 MB |

## N = 9

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 15, calib 14 | 0.2 MB |
| beta / v0.3.x | other 4 | 0.2 MB |
| cluster_only / Tcc_N9_L4_Recompute_20261012 | cluster_only 9 | 0.2 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_cov_v0114 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_cov_v0116_202610 | cluster_only 15 | 2.2 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_ope3_20261012 | cluster_only 6 | 0.3 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_20261013 | cluster_only 4 | 2.8 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_test | cluster_only 6 | 5.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_stfig5_T05b_2026 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_supp_v027_202610 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tableV_20261026 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tgtab_t16 | cluster_only 4 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tgtab_t17 | cluster_only 11 | 0.8 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tgtab_t17b | cluster_only 11 | 0.8 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tgtab_t17c | cluster_only 11 | 0.8 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tgtab_t17d | cluster_only 11 | 0.8 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_b14 | cluster_only 6 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_singlets | cluster_only 3 | 0.7 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_st_supp_20261025 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_t4ope_20261015 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_xnode_20261014 | cluster_only 2 | 0.0 MB |
| cluster_only / alpha_0.1.0_memory | cluster_only 7 | 0.0 MB |
| cluster_only / fuzzy_sphere_cpu_refactor_20260914 | cluster_only 132 | 0.9 MB |
| cluster_only / fuzzy_sphere_so5_dqcp_20260830 | cluster_only 115 | 0.4 MB |
| dmrg / dqcp_dmrg | other 1 | 0.0 MB |
| exact_l / rbm | other 49, gscan 21, calib 17, spectrum 2 | 0.5 MB |
| kimi / kimi | calib 11, other 1 | 0.0 MB |
| kproj_atlas / SO5DQCP_opt | other 34, kk 3, spectrum 2, ope 1 | 0.8 MB |
| kproj_atlas / atlas_v6 | other 1, spectrum 1 | 0.1 MB |
| kproj_atlas / legacy_reproduction | other 32, spectrum 21, ope 2 | 1.0 MB |
| so5fock / v0.0.1 | other 1 | 0.0 MB |
| tcc / Nlt9_windows_v027 | other 700, kk 13, calib 5, spectrum 5 | 583.2 MB |
| tcc / blind_formal_inputs | kk 129, ope 4, calib 2, parity 2, other 1, spectrum 1 | 51.2 MB |
| tcc / blind_inputs | kk 44, other 3, ope 1 | 5.4 MB |
| tcc / cov_v0114_review | other 10, kk 5, calib 3, ope 3, spectrum 2 | 2.8 MB |
| tcc / v0.1.x_review | other 5 | 0.2 MB |
| tcc / v0.2.7_N12a_3888_snapshot | ope 3, kk 2, calib 1, spectrum 1 | 0.7 MB |
| tcc_audit / audit_copy | other 4, kk 1 | 62.2 MB |
| tcc_branch / t4_operator | other 7 | 1.0 MB |
| tcc_gscan / gscan | gscan 7, other 4, calib 2 | 0.2 MB |
| tcc_release / Nle10_corrected | other 11, ope 1 | 27.4 MB |
| tcc_xy / xy | ope 1, other 1 | 0.6 MB |
| zw / v0.0.x | other 2, spectrum 2 | 0.3 MB |

## N = 10

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 5 | 0.1 MB |
| beta / v0.3.x | other 64 | 354.5 MB |
| beta_vs_zw / N10_compare | other 17, spectrum 2, calib 1, ope 1 | 0.3 MB |
| blindpd / N10_window_reanalysis | other 110, kk 73, blind_output 2, parity 1 | 42.3 MB |
| blindpd / blind_v0.3.0_20261021_tables | other 1 | 0.0 MB |
| blindpd / blind_v0.3.4_20261023_tables | other 1 | 0.0 MB |
| blindpd / workspace | other 2 | 0.7 MB |
| cluster_only / LockedSO5Test_20261002 | cluster_only 1 | 0.1 MB |
| cluster_only / Tcc_XY_Final_20261017 | cluster_only 2 | 0.6 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_b7_3329 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_ope3_20261012 | cluster_only 3 | 0.2 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_ope3_test | cluster_only 13 | 0.6 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_20261013 | cluster_only 4 | 1.4 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_test | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_stfig5_T05b_2026 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_supp_v0116_20261 | cluster_only 17 | 1.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_supp_v027_202610 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tableV_20261026 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_v0117e | cluster_only 16 | 0.9 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_singlets | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_st_supp_20261025 | cluster_only 2 | 0.0 MB |
| cluster_only / Zhou004_CPU_AB_20261005 | cluster_only 16 | 0.3 MB |
| cluster_only / ZhouOPE_v003_20260924 | cluster_only 89 | 41.6 MB |
| cluster_only / Zhou_v0.0.3_kk_l2_s11_20260924 | cluster_only 2 | 0.0 MB |
| cluster_only / Zhou_v0.0.3_l3_20260924 | cluster_only 4 | 0.1 MB |
| cluster_only / Zhou_v005_ParallelTune_20261006 | cluster_only 192 | 0.6 MB |
| cluster_only / alpha_0.1.0_memory | cluster_only 22 | 1.3 MB |
| cluster_only / blind_pd_20261021 | cluster_only 2 | 4.2 MB |
| cluster_only / dqcp_dmrg | cluster_only 1 | 0.0 MB |
| cluster_only / fuzzy_sphere_cpu_refactor_20260914 | cluster_only 4 | 0.0 MB |
| cluster_only / fuzzy_sphere_so5_dqcp_20260830 | cluster_only 216 | 1.2 MB |
| cluster_only / review_N10_exact_image_20261029 | cluster_only 3 | 0.0 MB |
| cluster_only / review_N10_followup_20261031 | cluster_only 5 | 0.1 MB |
| dmrg / dqcp_dmrg | other 33, ope 1 | 0.1 MB |
| kproj_atlas / SO5DQCP_opt | other 58, ope 6, kk 2, spectrum 2 | 4.1 MB |
| kproj_atlas / legacy_reproduction | other 39, spectrum 1 | 3.2 MB |
| tcc / N10_followup_5904 | kk 167, other 14, parity 3, blind_output 2 | 76.9 MB |
| tcc / N10_windows_v027 | other 132, kk 12, calib 4, spectrum 4 | 49.0 MB |
| tcc / blind_formal_inputs | kk 129, ope 4, calib 2, parity 2, other 1, spectrum 1 | 14.6 MB |
| tcc / blind_inputs | kk 44, other 3, ope 1 | 5.0 MB |
| tcc / bridge_download | parity 1 | 0.8 MB |
| tcc / v0.1.x_review | other 6, kk 3, calib 2, spectrum 2, ope 2 | 0.5 MB |
| tcc / v0.2.7_N12a_3888_snapshot | ope 3, kk 2, calib 1, spectrum 1 | 0.4 MB |
| tcc / windows_handoff | other 3 | 0.0 MB |
| tcc_audit / audit_copy | other 5, kk 1 | 18.6 MB |
| tcc_branch / t4_operator | other 70, spectrum 1 | 1.1 MB |
| tcc_gscan / gscan | gscan 7, other 6, calib 2 | 0.2 MB |
| tcc_release / Nle10_corrected | other 145, ope 8, spectrum 2 | 748.7 MB |
| tcc_release / Nle10_stable | other 84, spectrum 2, ope 1 | 303.8 MB |
| tcc_xy / xy | other 7, ope 3 | 0.7 MB |
| zhou / v0.0.1x_expts | other 61, spectrum 2 | 1.4 MB |
| zhou / v0.0.3-4_N12_early | other 1 | 0.0 MB |
| zhou / v0.0.4 | other 3 | 0.3 MB |
| zhou / v0.0.5 | other 4 | 0.1 MB |
| zhou_analysis / spectrum_extrap | other 4, spectrum 1 | 0.1 MB |
| zhou_ope / ope_routes | other 30, parity 2 | 349.0 MB |
| zw / v0.0.x | spectrum 17, other 15, kk 3 | 0.5 MB |

## N = 11

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 1 | 0.2 MB |
| beta / v0.3.x | other 5 | 0.4 MB |
| blindpd / blind_v0.3.4_20261023_tables | other 1 | 0.0 MB |
| cluster_only / Tcc_XY_Missing_20261017 | cluster_only 5 | 0.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_b7_3329 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_final2_3333 | cluster_only 11 | 0.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_final_3332 | cluster_only 7 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_hiscalar_3334 | cluster_only 7 | 0.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_j5_v0115_2026101 | cluster_only 56 | 1.8 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_ope3_test | cluster_only 7 | 0.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_20261013 | cluster_only 2 | 0.2 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_stfig5_T05b_2026 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_supp_v0116_20261 | cluster_only 22 | 1.4 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_t5_3328 | cluster_only 2 | 0.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tableV_20261026 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_j5_sub | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_ope3_20261012 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_singlets | cluster_only 5 | 0.1 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_t4ope_20261015 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_xnode_20261014 | cluster_only 1 | 0.0 MB |
| cluster_only / ZhouOPE_N11_phi_20260924 | cluster_only 1 | 0.0 MB |
| cluster_only / Zhou_v0.0.3_so5n11_20260924 | cluster_only 4 | 0.1 MB |
| cluster_only / Zhou_v0.0.3_so5n11_epyc64_20260924 | cluster_only 2 | 0.0 MB |
| cluster_only / alpha_0.1.0_memory | cluster_only 9 | 0.2 MB |
| cluster_only / fuzzy_sphere_cpu_refactor_20260914 | cluster_only 15 | 0.0 MB |
| cluster_only / fuzzy_sphere_so5_dqcp_20260830 | cluster_only 11 | 0.0 MB |
| cluster_only / phase_memory_n11_20260926 | cluster_only 2 | 0.0 MB |
| cluster_only / review_N11_C15_C20_KK_xeon1_20261028 | cluster_only 8 | 0.1 MB |
| dmrg / dqcp_dmrg | ope 1 | 0.0 MB |
| kproj_atlas / legacy_reproduction | other 6 | 0.0 MB |
| tcc / blind_formal_inputs | kk 129, ope 5, other 2, calib 2, parity 2, spectrum 1 | 14.3 MB |
| tcc / blind_inputs | kk 35, other 4 | 3.9 MB |
| tcc / bridge_download | other 1 | 0.0 MB |
| tcc / v0.1.x_review | calib 3, other 2, ope 2, spectrum 1, kk 1 | 0.1 MB |
| tcc / v0.2.7_N12a_3888_snapshot | ope 3, kk 2, calib 1, spectrum 1 | 0.3 MB |
| tcc_audit / audit_copy | other 1 | 0.0 MB |
| tcc_branch / t4_operator | other 46, kk 6, spectrum 1 | 10.1 MB |
| tcc_gscan / gscan | other 9, gscan 7, calib 2 | 0.2 MB |
| tcc_xy / xy | other 4, ope 1 | 0.6 MB |
| zhou / v0.0.1x_expts | other 2 | 0.4 MB |
| zhou / v0.0.3_N11 | other 16, parity 2 | 134.1 MB |
| zhou / v0.0.4 | other 3 | 0.0 MB |
| zhou / v0.0.5_N11complete | other 48, kk 7, ope 2, spectrum 1 | 7.2 MB |
| zhou / v0.0.5_N11cpuopt | other 36, kk 8, spectrum 1, ope 1 | 103.5 MB |
| zhou_analysis / spectrum_extrap | spectrum 1, parity 1, other 1 | 0.1 MB |
| zhou_ope / ope_routes | other 19, parity 2 | 3628.8 MB |

## N = 12

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 1 | 0.2 MB |
| beta / v0.3.x | other 14 | 1.1 MB |
| blindpd / N12_latest_v0.5.0 | blind_output 67, other 35, kk 14, ope 5 | 4.5 MB |
| blindpd / N12_mainchain_spectrum | other 22, blind_output 14 | 7.8 MB |
| blindpd / N12_prelim | other 17, ope 4 | 0.7 MB |
| blindpd / gate090_gate085_v0.3.5 | other 53, blind_output 8 | 9.3 MB |
| cluster_only / Tcc_XY_Lean_20261028 | cluster_only 3 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_parity_20261013 | cluster_only 3 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_stfig5_T05b_2026 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_supp_v0116_20261 | cluster_only 10 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_tableV_20261026 | cluster_only 16 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_n12_mainchain_bli | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_st_supp_20261025 | cluster_only 4 | 0.0 MB |
| cluster_only / ZhouN12OriginalBaseline_20260926 | cluster_only 2 | 0.8 MB |
| cluster_only / ZhouN12OriginalEPYC_20260926 | cluster_only 2 | 0.1 MB |
| cluster_only / Zhou_v005_ParallelTune_20261006 | cluster_only 113 | 45.5 MB |
| cluster_only / alpha_0.1.0_memory | cluster_only 10 | 0.2 MB |
| cluster_only / dqcp_dmrg | cluster_only 1 | 0.0 MB |
| cluster_only / exact_l_paper_benchmark_20260922 | cluster_only 1 | 0.0 MB |
| dmrg / dqcp_dmrg | other 9 | 0.0 MB |
| tcc / blind_formal_inputs | kk 32, ope 6, other 4, calib 3, parity 2 | 2.0 MB |
| tcc / blind_inputs | kk 25, other 6, ope 3, calib 2, parity 2, spectrum 1 | 2.1 MB |
| tcc / bridge_download | other 2 | 0.0 MB |
| tcc / v0.2.7_N12a_3888_snapshot | other 8, kk 3, calib 3, ope 3, spectrum 2 | 0.1 MB |
| tcc_branch / t4_operator | other 128, kk 76, ope 16, calib 8, spectrum 6 | 1.0 MB |
| tcc_gscan / gscan | other 31, gscan 24, calib 2 | 0.6 MB |
| zhou / v0.0.1x_expts | other 1 | 0.0 MB |
| zhou / v0.0.3-4_N12_early | other 74, spectrum 1, kk 1, ope 1 | 3.4 MB |
| zhou / v0.0.4 | ope 1, other 1 | 0.0 MB |
| zhou / v0.0.5 | other 3 | 2.6 MB |
| zhou / v0.0.5_N12deeper_3285 | other 137, kk 65, ope 15, spectrum 8, calib 6 | 4.9 MB |
| zhou / v0.0.5_N12extended | other 79, kk 13, calib 5, spectrum 2 | 3.4 MB |
| zhou / v0.0.5_N12gstar | other 10, spectrum 5, kk 1 | 2.5 MB |
| zhou_analysis / spectrum_extrap | other 18 | 5.9 MB |

## N = multi

| 代码家族 / 版本 | 物理量（文件数） | 大小 |
|---|---|---:|
| alpha / v0.x | other 105, calib 72 | 32.8 MB |
| beta / v0.3.x | other 41 | 0.3 MB |
| blindpd / _archive | blind_output 30, ope 15, other 3 | 65.4 MB |
| blindpd / blind_v0.3.0_20261021 | blind_output 14, ope 4, other 3 | 19.9 MB |
| blindpd / blind_v0.3.0_20261021_repro | blind_output 1 | 0.0 MB |
| blindpd / blind_v0.3.0_20261021_tables | other 11, blind_output 4 | 0.8 MB |
| blindpd / blind_v0.3.1_20261022 | ope 4, blind_output 1 | 16.0 MB |
| blindpd / blind_v0.3.1_20261022_repro | blind_output 1 | 0.0 MB |
| blindpd / blind_v0.3.2_20261022 | blind_output 3, ope 3 | 11.4 MB |
| blindpd / blind_v0.3.2_20261022_repro | blind_output 1 | 0.2 MB |
| blindpd / blind_v0.3.3_20261023 | ope 3, blind_output 1 | 10.6 MB |
| blindpd / blind_v0.3.3_20261023_repro | blind_output 1 | 0.2 MB |
| blindpd / blind_v0.3.4_20261023 | blind_output 13, ope 3, other 2 | 16.4 MB |
| blindpd / blind_v0.3.4_20261023_compare | other 4 | 0.2 MB |
| blindpd / blind_v0.3.4_20261023_repro | blind_output 1 | 0.2 MB |
| blindpd / blind_v0.3.4_20261023_tables | other 10, blind_output 4 | 0.8 MB |
| blindpd / dev_v0.3.5_20261025 | blind_output 30, ope 6, other 5 | 35.0 MB |
| blindpd / v0.4.0 | blind_output 26, other 5, ope 5 | 34.1 MB |
| blindpd / v0.4.1 | blind_output 10, other 9, ope 5 | 29.1 MB |
| blindpd / v0.5.0 | other 4, blind_output 3 | 0.3 MB |
| blindpd / v0.5.0-dev | blind_output 73, other 33, ope 5 | 73.0 MB |
| blindpd / workspace | other 15, ope 1 | 17.9 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_b19 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_final2_3333 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_final_3332 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_polish9_v0116b | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_polish9_v0116b.t | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_polish9b_v0116b. | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_polish9b_v0116b. | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_results_test_v022 | cluster_only 2 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_b14 | cluster_only 3 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_cleanup_20261013 | cluster_only 1 | 0.0 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_cleanup_20261014 | cluster_only 9 | 0.4 MB |
| cluster_only / Tcc_v0.0.1_20261011_review_ope3_20261012 | cluster_only 5 | 0.0 MB |
| cluster_only / Zhou004_N12Resume3064_20261006 | cluster_only 173 | 3.3 MB |
| cluster_only / Zhou005_N11CPUOpt_20261010 | cluster_only 113 | 35.5 MB |
| cluster_only / Zhou005_N11Complete_20261010 | cluster_only 17 | 5.0 MB |
| cluster_only / Zhou005_N12Deeper_20261010 | cluster_only 325 | 1.5 MB |
| cluster_only / Zhou005_N12Extended_20261010 | cluster_only 3 | 0.7 MB |
| cluster_only / Zhou005_N12Gstar_20261008 | cluster_only 201 | 0.5 MB |
| cluster_only / ZhouGScan_20260923_small | cluster_only 2 | 0.0 MB |
| cluster_only / ZhouN12FreezePilot_20261001 | cluster_only 1 | 0.0 MB |
| cluster_only / ZhouN12FreezePilot_20261001_retry2 | cluster_only 1 | 0.0 MB |
| cluster_only / ZhouN12KKOPE_20261002 | cluster_only 31 | 1.4 MB |
| cluster_only / ZhouN12KKOPE_20261002_cpu | cluster_only 79 | 0.2 MB |
| cluster_only / ZhouN12LockedTuning_20261002 | cluster_only 2 | 0.0 MB |
| cluster_only / ZhouN12OriginalBaseline_20260926 | cluster_only 1 | 0.0 MB |
| cluster_only / ZhouN12OriginalEPYC_20260926 | cluster_only 1 | 0.2 MB |
| cluster_only / ZhouSingletOPE_20260924 | cluster_only 2 | 0.0 MB |
| cluster_only / Zhou_v0.0.1 | cluster_only 1 | 0.0 MB |
| cluster_only / Zhou_v0.0.2_n22_20260923 | cluster_only 1 | 0.0 MB |
| cluster_only / Zhou_v0.0.3_l3_20260924 | cluster_only 8 | 0.0 MB |
| cluster_only / Zhou_v0.0.3_so5n11_20260924 | cluster_only 8 | 0.0 MB |
| cluster_only / Zhou_v0.0.3_so5n11_epyc64_20260924 | cluster_only 1 | 0.0 MB |
| cluster_only / Zhou_v0.0.4_N10LockedTune_20261003 | cluster_only 13 | 0.2 MB |
| cluster_only / alpha_0.1.0_memory | cluster_only 67 | 0.2 MB |
| cluster_only / dqcp_prepare_parallel | cluster_only 1 | 0.0 MB |
| cluster_only / exact_l_paper_benchmark_20260922 | cluster_only 3 | 0.0 MB |
| cluster_only / fuzzy_sphere_cpu_refactor_20260914 | cluster_only 57 | 0.4 MB |
| cluster_only / fuzzy_sphere_so5_dqcp_20260830 | cluster_only 67 | 0.8 MB |
| derived_analysis / misc | other 12 | 16.8 MB |
| dmrg / dqcp_dmrg | other 47, calib 3, ope 1 | 0.7 MB |
| exact_l / astra_research | calib 7, other 1 | 0.2 MB |
| gamma / v0.0.1 | other 6 | 0.2 MB |
| kimi / kimi | calib 25, other 5 | 0.1 MB |
| kproj_atlas / SO5DQCP_opt | other 50, spectrum 3 | 0.4 MB |
| kproj_atlas / legacy_reproduction | other 70, ope 8, spectrum 1 | 7.9 MB |
| so5fock / v0.0.1 | other 14 | 0.4 MB |
| tcc / blind_inputs | other 3 | 0.2 MB |
| tcc / bridge_download | other 1 | 0.0 MB |
| tcc / v0.1.x_review | other 97, ope 2, kk 1 | 3.2 MB |
| tcc / windows_handoff | other 10 | 2.6 MB |
| tcc_audit / audit_copy | other 89, ope 2 | 199.0 MB |
| tcc_branch / t4_operator | other 46, ope 1 | 1.1 MB |
| tcc_gscan / gscan | other 121, gscan 5 | 4.3 MB |
| tcc_release / Nle10_corrected | other 24 | 4.3 MB |
| tcc_release / Nle10_stable | other 31 | 114.7 MB |
| tcc_release / Nle11_catalog | other 25 | 97.1 MB |
| tcc_xy / xy | other 116, ope 2, blind_output 1 | 512.8 MB |
| zhou / v0.0.1x_expts | other 30 | 0.1 MB |
| zhou / v0.0.2 | other 1 | 0.0 MB |
| zhou / v0.0.3-4_N12_early | other 1 | 0.0 MB |
| zhou / v0.0.3_N11 | other 84, calib 1 | 60.8 MB |
| zhou / v0.0.4 | other 16 | 0.2 MB |
| zhou / v0.0.5 | other 235, kk 12 | 0.3 MB |
| zhou_analysis / spectrum_extrap | other 15 | 1.9 MB |
| zhou_ope / ope_routes | other 9 | 0.9 MB |
| zw / v0.0.x | other 28, spectrum 10 | 0.5 MB |

