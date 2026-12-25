# 旧 ordinary O5 N=10 来源追溯

日期：2026-10-04。**本地小文件与压缩包没有找到真 ordinary O5 N=10 的绝对 E0／逐态 L=0 谱；已定位真实远程粗、细 00p 缓存，后续可只读其头和逐态标签。三个能隙不构成完整谱一致。**

## 本地查找范围与结果

- 排除 tmp*、.git、Julia depot/runtime 后检查 O5 项目 3109 个松散文件；没有读取拒绝访问的临时目录。
- 按 SHA 去重检查 22 个压缩包，共 1701 个成员；逐包完整清单中 N10 相关成员及哈希保存在 JSON。只读小型 CSV/TOML/JSON/log，未展开或加载大缓存。
- `.n10-resume-worktree/.../n10_two_coupling_exact_wave_20260913` 含部署源码、合同和来源表，没有本地 N10 数值 endpoint 结果。
- 额外查找技术学习项目的旧工作树、remote_results 和 outputs；N10 全谱表仍是四味 DQCP，普通 O5 的本地逐态表只找到较小 N。

## 真正 ordinary O5 的远程入口

共同身份：六味 ordinary O5，Ne=Norb=10，R²=10；H=density−0.197 gradient−0.0985 field。旧 reviewed-cache 回执的参数位模式已解码核对。R²/nf/Ne 同时由生成源码绑定，读取当前远程头时应再次检查 identity。

粗 00p 缓存：

`/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904/n10scale_f7e1013_merge/mergedcache/nm10_q1p0_q2p0_pp0_ryp1_z1p0_z2p0_xp0_402bbe980c6c34dc22904abf434d3859549fd3f955301d6f48ad4c587048810b.fitzec`

历史数据 SHA256：`d0c6c52efcbfb52370eeb4f015ad8f95e8cc8633f307fb9e2436d69a48c3cfd4`；21,637,405,992 bytes；48 态；basis_dimension=47,451,204；原 eig_tol=1e-8。这里未重读整文件 SHA。

细 00p 替换：job1182，目录：

`/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904/n10fine_f7e1013_retry_afb7f7c6d15f58d8_00p`

authority SHA256：`a84c545053408312632064247c13181660d2d95972c09fe7fca6346700ecdcb5`；请求64态，eig_tol=1e-8，ncv=0。注意旧9月9日checkpoint仍写运行中，不能单独充当接受证明；应核对后来不可变 fine_sector_gate/SUCCESS/marker。来源 a_sources.tsv、audit_cache.py 和两份 checkpoint 的 SHA 全部在 JSON。

## 小读标签方法与覆盖限制

源码确认格式为 magic、UInt64 长度、TOML、basis记录，然后每态56字节标签和定长振幅向量。标签是 ell, energy, l2, c2, h_residual, l2_residual, c2_residual。可从文件尾的已知总态数反算首标签位置，逐态 seek，完全不读 GB 向量。按当前远程库存大小，粗48态和细64态 Float64 版本均给出首标签 offset=3,416,140,968。

旧 kind 中的 `complete` 指完成请求窗口，不是完整47,451,204维扇区谱。旧00p还包括其他偶L；必须过滤ell=0、检查标签残差并保留简并重数，再说明实际覆盖的低能前缀。不能由48/64文件态数直接声称完整L0谱。小读不能新认证整文件向量载荷完整性。

## 已排除的误匹配

`atlas_v6/nm10/spectrum_normalized.csv` 和 `clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3/summary.csv` 的 model_id 均为 `so5_dqcp_sp4_half_filled`，不是 ordinary O5；其 E0≈13.317396353877907 不能使用。完整路径、SHA 和首行身份字段见 JSON。

本报告不把上轮保留的T2/S/T4相对能隙提升为逐态或完整谱验证。远程标签提取由根代理单独进行，其新回执应独立引用。未运行ED、未修改旧文件。
