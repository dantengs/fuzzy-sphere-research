# SO(5) DQCP 专用 K 投影

这个目录只处理四味、半填充的 SO(5) DQCP：

| 项目 | SO(5) DQCP（本目录） | O(5) vector model（`../o5_run`） |
|---|---|---|
| 微观 flavour 数 | 4 | 6（五个 vector + 一个 singlet） |
| 填充 | `Ne=2*N_orb`，即 `nu=2` | `Ne=N_orb`，即 `nu=1` |
| 全局对称性 | `Sp(2) ~= Spin(5)`，玻色 sector 为 SO(5) | 显式 O(5) vector |
| Hamiltonian | `GetDenIntTerms + GetPairIntTerms` | density/gradient/field |
| 参数 | 论文逐尺寸 `V/U` | `(U1,h1)=(0.197,-0.0985)` 附近 |
| 生成元系数 | 必须在 DQCP 态上重新拟合 | 只适用于 O(5) vector model |

`dqcp_k_projection.jl` 从 DQCP 自己的局域密度平方与辛配对平方构造
`Lambda_z=P_z+K_z`。SO(5) vector-gradient 修正只作为可选敏感性测试，不进入默认拟合。
低能拟合最小化真空泄漏，
并用 `S -> partial S` 的 CFT 矩阵元归一化。`phi` 与 `T` 后裔没有参与拟合，
用作独立 holdout。

首轮质量门包括：

1. 四味、半填充模型身份断言；
2. 局域密度积分与 `GetDenIntTerms` / `GetPairIntTerms` 的仿射一致性；
3. Hamiltonian 本征残差；
4. 真空泄漏及 `phi/T` 后裔 fidelity；
5. singlet、vector 5、tensor 14 三通道的小 `K^dagger K` 谱与 target-cutoff closure。

拟合只有同时通过 Gram 秩、条件数（默认不超过 `1e5`）、真空泄漏不退化和
`phi/T` holdout 四道门才会用于 K 谱；
否则自动保留原始 DQCP 能量密度生成元，并标为
`raw_dqcp_generator_retained_fit_rejected`。通过质量门的 N=5--8 canonical run 已进一步
把投影系数实际施加到态上，并完成 forward/backward OPE 提取。

FuzzifiED 1.3.0 的 `GetPairingObs` 默认分支存在 monopole-charge 符号不一致；本项目显式
使用内部自洽的 `mom_incr=false` 分支，并要求其球面积分在数值上重新匹配
`GetPairIntTerms`。若匹配残差大于 `1e-8`，程序直接停止，不生成 K 谱。

低 N 运行：

```powershell
..\..\.runtime\julia-1.10.12\bin\julia.exe --project=.. --threads=4 `
  .\dqcp_k_projection.jl --nm=5 --states=24 --target-states=36 `
  --outdir=.\results\nm5
```

`N=4` 没有注册的应力调谐点，只允许显式给参数并作为 smoke test：

```powershell
..\..\.runtime\julia-1.10.12\bin\julia.exe --project=.. --threads=4 `
  .\dqcp_k_projection.jl --nm=4 --v0=-0.86429 --states=16 `
  --target-states=24 --outdir=.\results\nm4_smoke
```

这个 smoke test 的两个默认候选在校准真空上只有一个独立方向（Gram 秩 `1/2`）。即使
秩亏零空间把训练泄漏压到数值零，拟合系数也不可辨识，所以质量门会保留 raw 生成元；
这不是 Hamiltonian 或 `K^dagger K` 求解失败。

N=7、8 的 canonical 运行使用同一截断以便跨尺寸比较：

```powershell
..\..\.runtime\julia-1.10.12\bin\julia.exe --compiled-modules=no `
  --project=.. --threads=8 .\dqcp_k_projection.jl --nm=8 `
  --states=24 --target-states=40 --num-th=8 `
  --outdir=.\results\nm8_default
```

投影态 OPE（包括第二个 tensor scalar primary `T'`）：

```powershell
..\..\.runtime\julia-1.10.12\bin\julia.exe --compiled-modules=no `
  --project=.. --threads=8 .\dqcp_projected_ope.jl --nm=8 `
  --states=24 --target-states=40 --num-th=8 `
  --outdir=.\results\nm8_projected_ope
```

N=5--8 合并表位于 `results/projected_ope_summary.md` 和
`results/projected_ope_n5_n8.csv`。低阶 S/J/T/stress 的投影 OPE 与旧结果在机器精度内
一致；高阶 `T'` 是相邻能量本征态的 K-primary 混合，必须使用投影后的三点矩阵元。

测试：

```powershell
..\..\.runtime\julia-1.10.12\bin\julia.exe --project=.. `
  .\test_dqcp_k_projection.jl
```
