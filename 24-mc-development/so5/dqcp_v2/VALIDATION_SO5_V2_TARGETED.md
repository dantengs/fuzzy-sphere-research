# SO(5) DQCP v2 针对性升级与同耦合 ED 对照报告

- **总验收状态**：`UNRESOLVED_REQUIRED_GATES`（总耗时 `4148.1 s`，`32` 进程）
- **核心算法栈**：`QuadratureStrang2`（LLL 球面求积真二阶 $O(\Delta\tau^2)$ 无符号 HS）+ 106-bit 复数 Double-Double 自适应稳定化 + 扩展 IR 配对算符基 `V_{2m}`（隔离 `V0` 底台）+ 集体时间零模 pCN

## 1. 主运行与精确 ED 逐项对照（$g = 1.0$）

| $N$ | 链数 (训练/验证) | $\Delta\tau / \Theta$ | $E_0$ (PQMC vs ED) | $m^2$ (PQMC vs ED) | $E_\phi$ (PQMC vs ED) | $E_J$ (PQMC vs ED) | $E_T$ (PQMC vs ED) | $E_S$ (PQMC vs ED) | $\Delta_S^{(J)}$ (PQMC vs ED) | 门控状态 |
|---:|---:|---:|---|---|---|---|---|---|---|---|
| **4** | `64` (`32/32`) | `0.036 / 5.33` | `3.584 ± 0.107` / `3.581` | `1.5214 ± 0.0208` / `1.5208` | `1.585 ± 0.027` / `1.568` | `5.137 ± 0.129` / `4.978` | `4.001 ± 0.051` / `3.928` | **`8.724 ± 0.672`** / **`7.731`** | **`3.396 ± 0.270`** / **`3.106`** | `UNRESOLVED_REQUIRED_GATES` |
| **5** | `96` (`48/48`) | `0.036 / 5.76` | `4.825 ± 0.107` / `4.930` | `1.3375 ± 0.0156` / `1.3241` | `1.421 ± 0.020` / `1.420` | `4.488 ± 0.068` / `4.575` | `3.533 ± 0.044` / `3.555` | **`6.852 ± 0.394`** / **`6.922`** | **`3.053 ± 0.176`** / **`3.026`** | `UNRESOLVED_REQUIRED_GATES` |
| **8** | `96` (`48/48`) | `0.040 / 6.48` | `9.017 ± 0.172` / `9.034` | `1.0082 ± 0.0150` / `—` | `1.138 ± 0.019` / `1.132` | `3.780 ± 0.053` / `3.754` | `2.813 ± 0.040` / `2.827` | **`4.958 ± 0.456`** / **`5.433`** | **`2.623 ± 0.241`** / **`2.894`** | `UNRESOLVED_REQUIRED_GATES` |

## 2. 双控制组（$\Delta\tau/2$ 与深 $\Theta$）、最坏路径 50/70 位原始场核验与门控明细

### $N = 4, g = 1.0$
- **门控结果**：`UNRESOLVED_REQUIRED_GATES`（未过项：`['window_plateau', 'dt_control', 'theta_control']`），旗标：`{'primary_singlet_resolved': True, 'singlet_snr': True, 'window_plateau': False, 'reweight_ess': True, 'thermal_drift': True, 'autocorrelation': True, 'end_to_end_high_precision': True, 'dt_control': False, 'theta_control': False, 'ed_benchmark': True}`
- **采样与热化**：Kish ESS = `0.9741`，接受率 = `0.641`，$\tau_{\mathrm{int}, E} = 0.59$，$\tau_{\mathrm{int}, m^2} = 0.72$，`B3-B2` 漂移 $z_E = -0.13, z_{m^2} = 0.97$
- **原始场 $\xi \to$ 50/70 位矩阵指数全链路最坏链核验**：`EMPIRICALLY_VERIFIED_HIGH_PREC` （最高条件数 $\kappa = 1330.5$，全矩阵与 $\log w$ 最大绝对误差 **`8.55e-14`** $< 10^{-10}$）
- **步长控制 dt vs dt/2**：`UNRESOLVED` — $\Delta E = +0.1154 \pm 0.1762$，$\Delta m^2 = -0.01814 \pm 0.03437$，$\Delta(\Delta_S^{(J)}) = -0.3366 \pm 0.3732$
- **投影控制 Theta vs Theta_deep**：`UNRESOLVED` — $\Delta E = +0.0875 \pm 0.1684$，$\Delta m^2 = -0.00442 \pm 0.03247$，$\Delta(\Delta_S^{(J)}) = +0.4485 \pm 0.5320$

### $N = 5, g = 1.0$
- **门控结果**：`UNRESOLVED_REQUIRED_GATES`（未过项：`['window_plateau', 'dt_control', 'theta_control']`），旗标：`{'primary_singlet_resolved': True, 'singlet_snr': True, 'window_plateau': False, 'reweight_ess': True, 'thermal_drift': True, 'autocorrelation': True, 'end_to_end_high_precision': True, 'dt_control': False, 'theta_control': False, 'ed_benchmark': True}`
- **采样与热化**：Kish ESS = `0.9737`，接受率 = `0.614`，$\tau_{\mathrm{int}, E} = 0.56$，$\tau_{\mathrm{int}, m^2} = 0.69$，`B3-B2` 漂移 $z_E = 0.41, z_{m^2} = -0.67$
- **原始场 $\xi \to$ 50/70 位矩阵指数全链路最坏链核验**：`EMPIRICALLY_VERIFIED_HIGH_PREC` （最高条件数 $\kappa = 1471.0$，全矩阵与 $\log w$ 最大绝对误差 **`7.91e-13`** $< 10^{-10}$）
- **步长控制 dt vs dt/2**：`UNRESOLVED` — $\Delta E = +0.1572 \pm 0.1619$，$\Delta m^2 = -0.01913 \pm 0.02517$，$\Delta(\Delta_S^{(J)}) = +0.0851 \pm 0.4261$
- **投影控制 Theta vs Theta_deep**：`UNRESOLVED` — $\Delta E = -0.0912 \pm 0.1814$，$\Delta m^2 = +0.01293 \pm 0.02819$，$\Delta(\Delta_S^{(J)}) = +0.5835 \pm 0.8645$

### $N = 8, g = 1.0$
- **门控结果**：`UNRESOLVED_REQUIRED_GATES`（未过项：`['window_plateau', 'dt_control', 'theta_control']`），旗标：`{'primary_singlet_resolved': True, 'singlet_snr': True, 'window_plateau': False, 'reweight_ess': True, 'thermal_drift': True, 'autocorrelation': True, 'end_to_end_high_precision': True, 'dt_control': False, 'theta_control': False, 'ed_benchmark': True}`
- **采样与热化**：Kish ESS = `0.9698`，接受率 = `0.546`，$\tau_{\mathrm{int}, E} = 0.57$，$\tau_{\mathrm{int}, m^2} = 0.75$，`B3-B2` 漂移 $z_E = 1.66, z_{m^2} = -1.66$
- **原始场 $\xi \to$ 50/70 位矩阵指数全链路最坏链核验**：`EMPIRICALLY_VERIFIED_HIGH_PREC` （最高条件数 $\kappa = 840.9$，全矩阵与 $\log w$ 最大绝对误差 **`7.61e-13`** $< 10^{-10}$）
- **步长控制 dt vs dt/2**：`UNRESOLVED` — $\Delta E = +0.1712 \pm 0.2794$，$\Delta m^2 = -0.01727 \pm 0.02291$，$\Delta(\Delta_S^{(J)}) = -0.1796 \pm 0.3331$
- **投影控制 Theta vs Theta_deep**：`UNRESOLVED` — $\Delta E = -0.0554 \pm 0.2690$，$\Delta m^2 = -0.01505 \pm 0.02403$，$\Delta(\Delta_S^{(J)}) = +0.3284 \pm 0.4524$
- **$N=8$ IR 算符基扩展同验证集对照**：`(V2, V4)` $\Delta_S^{(J)} = 2.7958 ± 0.3222$ vs **`(V2, V4, V6)` $\Delta_S^{(J)} = 2.6234 ± 0.2407$** （精确 ED = `2.8945`）

