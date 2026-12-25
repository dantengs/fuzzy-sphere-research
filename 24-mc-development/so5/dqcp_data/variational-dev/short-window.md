# N=12、g=1 的历史短窗交叉检查

2026-12-12，在 ResearchCluster 原位只读汇总。下表不用 ED，也未重新采样。按算符定义将 V1 调整至 V2 的单向自旋约定后，18 个公共时间点的最大绝对相对差为 φ 0.552%、∂J 1.595%、T 1.459%、∂T 0.743%。改看每版各自的 C(τ)/C(0) 时，最大绝对相对差依次为 0.261%、1.473%、0.895%、0.157%。这表明短窗内没有明显整体倍数错误。不同投影、锚点和离散化造成的效应仍混合在差值中。

## 从算符定义换算

- 两版均用投影球谐 YℓM/Y₀₀ 和 1/(2ℓ+1) 磁分量平均。V1 的 [角动量带](../../../../01-so5-pqmc/20261212-production/so5_sphere_qmc/angular.py#L111) 与 V2 的 [矩阵](../../../../01-so5-pqmc/20261211-v2/dqcp_v2/operators.py#L159) 对 ℓ=0,1,2 使用相同对角元和升降约定。负 M 的整体相位在同算符两点函数中抵消。
- [V1 收缩](../../../../01-so5-pqmc/20261212-production/cpp_cpu/correlators.hpp#L309) 对 up 和 down 两个自旋方向循环，φ 和 ∂J 各累加两项，仅除以角动量简并度。对比 [V2 单向升自旋](../../../../01-so5-pqmc/20261211-v2/dqcp_v2/correlators.py#L552) 时，应将 V1 这两列除以 2。T 的单向 Wick 结果为 2[(tr X)²−tr(X²)]，V1 每个方向给出半份。∂T 的四项也各带 1/2。因此 T 和 ∂T 已经在两个方向上平均，不再除以 2。两方向的对称关联只用于系综比较，逐构型没有相等要求。这里没有根据实测值反推比例。
- 核对集群目录后，V1 的 operators.py、correlators.py 和 angular.py（前者在 cpp_cpu，其余在 so5_sphere_qmc）与本地按 LF 规范化后的 SHA-256 一致。V1 目录下只有预编译库，未做 C++ 二进制到源的认证。V2 的 operators.py 一致，实际 correlators.py 与本地新版散列不同，已现场检查历史函数仍明确标注单向自旋、M 平均并保留两个张量交换项。

## 观测与误差

- V1 的 [求和约定](../../../../01-so5-pqmc/20261212-production/so5_sphere_qmc/correlators.py#L1060) 使用每链单独的二进制指数。还原每条链的分子 U = ldexp(c2, acc_corr_w_exp) 与分母 W = ldexp(acc_corr_w_sum, acc_corr_w_exp)，先加总分子与分母再相除。只用最终 2,400 扫的累积档。800 和 1,600 扫属于嵌套样本，不再加进来。读取了 96 个分片，确认 96 个不同的分片号与种子标识、总计 256 条链。所有分片均已热身，预热 1,000 扫，测量间隔 1，6 锚点，284 片，步长 0.04，Θ=11.36，strang4。未逐个校验 V1 断点的历史文件摘要。
- V2 取 Stage-1 主组 (`stage1_N12_g1.0_main.json`) 的 summary.multiplet_curves，文件 SHA-256 为 3cb5dd0f2215390361d724a6f8869d3846f989da69e68a24782535ba827900c3，已对照集群原件。使用 512 条主组链、每链三块共 360 次测量，4 锚点，328 片，步长 0.04，Θ=13.12。V2 的[分块汇总](../../../../01-so5-pqmc/20261211-v2/dqcp_v2/so5_pqmc.py#L603)按相同间隔平均锚点，并使用总重权分母。此处复用原摘要的均值与标准误，没有再次解包 V2 全部原始链。
- 表内均为 100×(C₁/C₂−1)，± 为百分点。V1 由 256 次整链删一重算标准误，V2 采用原摘要中的整链删一误差。对两版按独立近似用 100×hypot(SE₁/C₂, C₁ SE₂/C₂²) 做一阶传播，未证明跨版无相关。相邻时间高度相关，不能把各项视作独立检验。数据仅供探索，不得将两版合并成同一批估计或据此认定晚时间激发态已受控。

| τ | φ | ∂J | T | ∂T |
|---:|---:|---:|---:|---:|
| 0.00 | -0.292 ± 0.550 | +0.120 ± 0.564 | -0.569 ± 0.909 | -0.586 ± 0.602 |
| 0.04 | -0.287 ± 0.574 | +0.179 ± 0.601 | -0.558 ± 0.945 | -0.622 ± 0.632 |
| 0.08 | -0.331 ± 0.595 | +0.028 ± 0.632 | -0.613 ± 0.986 | -0.651 ± 0.664 |
| 0.12 | -0.338 ± 0.618 | +0.082 ± 0.667 | -0.618 ± 1.029 | -0.652 ± 0.696 |
| 0.16 | -0.340 ± 0.639 | +0.146 ± 0.697 | -0.674 ± 1.060 | -0.618 ± 0.716 |
| 0.20 | -0.348 ± 0.661 | +0.109 ± 0.738 | -0.670 ± 1.095 | -0.648 ± 0.743 |
| 0.24 | -0.427 ± 0.679 | +0.172 ± 0.772 | -0.783 ± 1.124 | -0.731 ± 0.762 |
| 0.28 | -0.459 ± 0.704 | +0.181 ± 0.811 | -0.809 ± 1.175 | -0.697 ± 0.802 |
| 0.32 | -0.457 ± 0.724 | +0.168 ± 0.859 | -0.872 ± 1.228 | -0.689 ± 0.840 |
| 0.36 | -0.473 ± 0.746 | +0.367 ± 0.906 | -0.893 ± 1.257 | -0.635 ± 0.866 |
| 0.40 | -0.480 ± 0.763 | +0.300 ± 0.954 | -0.934 ± 1.279 | -0.677 ± 0.884 |
| 0.44 | -0.471 ± 0.786 | +0.665 ± 1.016 | -0.916 ± 1.323 | -0.577 ± 0.923 |
| 0.48 | -0.473 ± 0.805 | +0.938 ± 1.084 | -1.013 ± 1.353 | -0.575 ± 0.952 |
| 0.52 | -0.474 ± 0.824 | +0.899 ± 1.187 | -1.103 ± 1.386 | -0.492 ± 0.985 |
| 0.56 | -0.483 ± 0.837 | +1.299 ± 1.249 | -1.160 ± 1.402 | -0.616 ± 1.009 |
| 0.60 | -0.535 ± 0.861 | +1.219 ± 1.400 | -1.381 ± 1.449 | -0.671 ± 1.050 |
| 0.64 | -0.513 ± 0.879 | +1.595 ± 1.536 | -1.394 ± 1.486 | -0.479 ± 1.074 |
| 0.68 | -0.552 ± 0.900 | +1.243 ± 1.729 | -1.459 ± 1.522 | -0.743 ± 1.110 |

## 可复核的统计命令

以下为集群端执行的命令，只打印汇总差值、误差和覆盖范围。原始断点留在原目录。

```bash
cd /scratch/researcher/DQCP_PQMC_20261207_delta_s/campaigns/delta_s_scan_20261207/checkpoints/ds_N12_g1.00
OPENBLAS_NUM_THREADS=1 /scratch/researcher/venv_dqcp_v2/bin/python -B - <<'PY'
import glob, json, hashlib, numpy as np
from pathlib import Path
manifest=Path("/scratch/researcher/DQCP_PQMC_20261211_so5_v2/campaigns/stage1_ed_closure_20261211/points/N12_g1.0/N12_g1.0_main.json")
buf=manifest.read_bytes()
assert hashlib.sha256(buf).hexdigest()=="3cb5dd0f2215390361d724a6f8869d3846f989da69e68a24782535ba827900c3"
v2=json.loads(buf)["summary"]["multiplet_curves"]
keys=["phi_perp","dJ","tensor_T","dT"]
rows=[];den=[];chunks=set(); seeds=set(); designs=set()
for f in sorted(glob.glob("chunk_*.npz")):
 with np.load(f,allow_pickle=False) as z:
  m,c=[json.loads(str(z[k].item())) for k in ("meta_json","corr_meta_json")]
  assert m["n"]==12 and m["g"]==1 and m["done_sweeps"]==2400 and m["done_warmup"]
  assert m["avg_spatial"] and c["tau_steps"]==list(range(18)) and c["count"]==2400
  assert np.allclose(c["taus"],np.arange(18)*.04,atol=1e-14,rtol=0)
  chunks.add(m["chunk_id"]);seeds.add(m["seed_entropy"])
  designs.add(tuple(m[k] for k in ("backend","engine","weight_log_scale","bridge_weight","bridge_theta0","anchor_grid_step")))
  exp=z["acc_corr_w_exp"]
  den.append(np.ldexp(z["acc_corr_w_sum"],exp))
  rows.append(np.ldexp(np.stack([z["c2_"+k].real for k in keys],axis=1),exp[:,None,None]))
a=np.concatenate(rows);w=np.concatenate(den)
assert len(chunks)==len(seeds)==96 and len(designs)==1 and a.shape==(256,4,18)
assert np.isfinite(a).all() and np.isfinite(w).all() and (w>0).all()
a[:,:2]*=.5
x=a.sum(0)/w.sum()
loo=(a.sum(0)-a)/(w.sum()-w)[:,None,None]
se=(255*np.var(loo,axis=0))**.5
y=np.array([v2[k]["values"][:18] for k in keys])
sy=np.array([v2[k]["se"][:18] for k in keys])
r=100*(x/y-1)
s=100*np.hypot(se/y,x*sy/y**2)
shape=100*((x/x[:,:1])/(y/y[:,:1])-1)
print("summary",len(w),len(chunks),len(seeds),list(designs)[0][:2])
print("relative differences percent, approximate independent SE percent, normalized shape differences percent")
print(json.dumps([np.round(mat,5).tolist() for mat in (r,s,shape)],allow_nan=False))
PY
```
