# 点分裂 O_T4 / O_T2：N8–N12 集群方案（草案，**未提交**，等用户确认）

日期 2026-11-09。代码：本目录 `pointsplit.jl`（算符）+ `ps_run.jl`（生产驱动）+ Tcc 源码树 `fuzzysphere_template_src`（v0.3.1）。
小 N 门槛见 [03_pointsplit_results.md](03_pointsplit_results.md)。

## 1. 计算内容

对已有 run 的 (0,0) L0 窗口里的源态（vac、S、v、T、T4，外加 Δ≤5 的 C2∈{0,2,5,14} 态），对每个 SO(4) 块
c∈{z=(0,0), h=(½,½), e=(1,1)} 和 l=0…lmax，把 Φ^{u_c}_l 作用到源态上，像落在**完整**中间空间
（(0,0)/(½,½)/(1,1) 扇区、总角动量 l），存 Gram 矩阵 (2l+1)Y′Y。不做本征求解。O_T4、O_T2 和所有比值都由这些 Gram 在后处理中得到。

每个 (c,l) 的 Gram 一算完就原子写盘（`out/grams/<c>_l<l>.ckpt`），重跑自动跳过已完成的；最坏情况下中断只丢一个 (c,l)。

## 2. 数据来源（2026-11-09 只读核对）

`/nfs/work/researcher/` 下；归档 = `/archive/researcher/fuzzy_sphere/SO5DQCP/ckpt_le11_20261022/SO5DQCP_N<NN>_ckpt_20261022.tar.zst`（VERIFIED）。

| N | run（result.ckpt：C2 与能量标定，都在 NFS） | (0,0) L0 eig.ckpt | 段基（basis_sha 前 8 位，取自 fullQ manifest） | 半整数段基 |
|---|---|---|---|---|
| 8 | `Tcc_v0.0.1_20261011/results/supp_v027_20261016/N8` | run 内，在 NFS（4.1 MB） | run 内 `segment_spaces.ckpt`（4.6 MB） | `build` |
| 9 | `…/supp_v027_20261016/N9` | **归档 N09**（42 MB） | **归档 N09** `segment_spaces.ckpt`（44 MB），41857bf4 | `build` |
| 10 | `…/supp_v027_20261016/N10` | **归档 N10**（154 MB） | **归档 N10** `segment_spaces.ckpt`（438 MB），4ed63744 | `build` |
| 11 | `…/supp_v0116_20261012/N11` | **归档 N11**（983 MB） | `segment_split`：bases 在 NFS，space_0/1 载荷 **归档 N11**（1.3 / 2.2 GB），1c502da9 | **归档 N11** `ope3_20261012/N11/half/segment.ckpt`（2.0 GB） |
| 12 | `…/supp_v0116_20261012/N12` | run 内，在 NFS（3.9 GB，约 45 个向量，维数 1.08e7） | run 内 `segment_split`（46 GB），470e0d74 | `ope3_20261012/N12/half/segment.ckpt`（9.6 GB，NFS） |

归档文件**只读**：用 `zstd -dc … | tar -x <所需路径>` 解到新目录 `/nfs/work/researcher/Tcc_pointsplit_20261109/inputs/N<N>/`，
解出后核对 sha256.txt；不改动原 run 目录。`ps_run.jl` 会检查 eig.ckpt 记录的 basis_sha 与段基一致，不一致立即失败。

## 3. 部署

`/nfs/work/researcher/Tcc_pointsplit_20261109/code/`：`fuzzysphere_template_src/src`（v0.3.1）+ `pointsplit.jl` + `ps_run.jl`，
记录各文件 sha256 与树哈希。环境用生产 `Tcc_v0.0.1_20261011/env.sh`（FuzzifiED 2.0.1 + 替换的 comp_operator.jl）。
先在 N8 上用同一套部署跑一遍，和本机 N≤7 的门槛对照（选择定则、Q_G 恒等式），确认环境可用。

## 4. 作业（提议）

| 作业 | N | lmax | 节点 | 线程 | 内存 | 说明 |
|---|---|---|---|---|---|---|
| P1 | 8, 9 | 全部 l（2N−2） | example-node-512-1（单 socket） | 8 与 16 各跑一次 N9 | 32 GB | 试点：环境核对 + 线程标度实测；N8/N9 的全核（接触求和规则、θ 分裂、K2）数据 |
| P2 | 10 | 全部 l（18） | example-node-512-1（单 socket） | 由 P1 实测定 | 由 P1 外推 | (½,½) 各 l 总维数约 2e7 |
| P3 | 11 | 先 l≤4，全部 l（20）视 P2 耗时再定 | example-node-512-1（单 socket） | 由 P1/P2 定 | 由 P2 外推 | (½,½) 各 l 总维数估计约 2e8 |
| P4 | 12 | 4 | example-node-384-0 | 由 P2/P3 定 | ≈ 段基 46 GB + 半段基 9.6 GB + 像向量（见下） | |

全部 `--hint=nomultithread`；example-node-512-0 目前 drained，不用；同一节点上线程总数不超过物理核数
（epyc9755：256 物理核；xeon8474c：2×48）。

**核数尚无实测依据**：本机 N≤7 每个 (c,l) 不到 1 s，不能外推。P1 用 N9 在 8 和 16 线程下各跑一次，
按实测加速比定 P2–P4 的线程数，这一步就是核数的来源。可参照的同类耗时：N12 fullQ（四费米子 Q_G 插入 r0–r3 等，
`fullQ_mainchain_20261028/N12/run_manifest.toml`）全程 3806 s。

**像向量内存**（每个 (c,l) 同时驻留 n_src 个像）：N12 的 (½,½) L0/L1 维数 2.86e7 / 8.53e7（`src/ope.jl` HALF_DIMS），
L2–L4 估计 1.3e8–2.5e8；n_src≈10 时每个 (c,l) 最多约 20 GB。`image_bytes` 默认上限 64e9，超过即报错停止。

## 5. 需要用户确认的事项

1. 是否从 NAS 归档解出 N9–N11 的输入（只读归档，写新目录，约 9 GB）。
2. 作业 P1 的配置（之后的核数由 P1 实测决定，再报一次）。
3. lmax：局域核 K2（=θ→0 点分裂的首项，因为 Σ_l O_l 与 Σ_l l(l+1) O_l 在 55 通道恒为零）和接触求和规则需要全部 l，
   N≤10 全算，N11 视耗时，N12 只算 l≤4（单 l 算符；全部 l 的中间空间总维数约 1e9 量级，不可行）。
