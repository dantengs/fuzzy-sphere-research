# FP64 projector benchmark

Calibrated T4/L4 CUDA run on cuda. PyTorch 2.14.1+cu130, CUDA 13.0, GPU Tesla T4, VRAM 14.5632 GiB.

## Kernel throughput

The EPYC references are worker milliseconds per chain. With one chain per core, 256 ideal parallel cores finish a 256-chain operation in one worker time. Device ms/chain is synchronized batch wall time divided by chain count, including both sequential chunks at N=48. Thus the 256-chain kernel wall speedup is `EPYC worker ms / (256 × device ms/chain)`. The one-core throughput ratio is `EPYC worker ms / device ms/chain`. Both exclude initialization and statistical analysis. Quick runs measure eight chains and omit the 256-chain comparison.

| N | Chains | Operation | EPYC ms/chain/core | Device ms/chain | Batch wall ms | vs 1 core | vs 256 cores | Peak CUDA MiB |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 8 | 32 | Slice update | 0.145 | 0.930215 | 29.7669 | 0.155878 | 0.000608898 | 40.4409 |
| 8 | 32 | Time pair | 1.14 | 5.80049 | 185.616 | 0.196535 | 0.000767716 | 40.4409 |
| 12 | 32 | Slice update | 0.202 | 1.24068 | 39.7019 | 0.162814 | 0.00063599 | 89.8706 |
| 12 | 32 | Time pair | 2.13 | 7.4957 | 239.862 | 0.284163 | 0.00111001 | 89.8706 |
| 16 | 32 | Slice update | 0.286 | 1.51679 | 48.5373 | 0.188556 | 0.000736547 | 162.754 |
| 16 | 32 | Time pair | 3.47 | 10.1082 | 323.463 | 0.343285 | 0.00134096 | 162.754 |
| 24 | 32 | Slice update | 0.552 | 2.40806 | 77.058 | 0.22923 | 0.000895429 | 416.717 |
| 24 | 32 | Time pair | 9.63 | 19.2203 | 615.049 | 0.501033 | 0.00195716 | 416.717 |
| 32 | 32 | Slice update | 0.989 | 3.53639 | 113.164 | 0.279664 | 0.00109244 | 823.888 |
| 32 | 32 | Time pair | 90.94 | 32.8634 | 1051.63 | 2.76722 | 0.0108094 | 823.888 |

## Richardson extrapolation and exact ED

The anisotropy reference is zero by SO(5) symmetry. SEs are independent-mesh jackknife errors propagated through the extrapolation. A dash marks an unavailable estimate.

| N | Θ | Quantity | Extrapolated | SE | ED | Difference | z | Fit status |
|---:|---:|---|---:|---:|---:|---:|---:|---|
| 5 | 4.8 | E0 | 8.45334 | 1.24078 | 6.74138 | 1.71196 | 1.37974 | ok |
| 5 | 4.8 | m2_iso | 0.971745 | 0.211592 | 1.33128 | -0.35954 | -1.69921 | ok |
| 5 | 4.8 | alpha_qmc | — | — | 0.485024 | — | — | window_mismatch |
| 5 | 4.8 | so5_rel_anisotropy | 0.0252006 | 0.00677157 | 0 | 0.0252006 | 3.72153 | ok |
| 5 | 4.8 | phi_perp_gap | 1.34743 | 0.298082 | 1.22304 | 0.124393 | 0.417313 | ok |
| 5 | 4.8 | phi_perp_dimension | — | — | 0.593203 | — | — | window_mismatch |
| 5 | 4.8 | tensor_T_gap | 3.38447 | 0.554944 | 3.05514 | 0.329332 | 0.593451 | ok |
| 5 | 4.8 | tensor_T_dimension | — | — | 1.48182 | — | — | window_mismatch |
| 5 | 4.8 | dphi_gap | 3.25199 | 0.745534 | 3.46774 | -0.215749 | -0.289388 | ok |
| 5 | 4.8 | dphi_dimension | — | — | 1.68194 | — | — | window_mismatch |
| 5 | 4.8 | current_J_gap | — | — | 4.12351 | — | — | window_mismatch |
| 5 | 4.8 | singlet_S_gap | — | — | 6.18057 | — | — | method_mismatch |
| 5 | 4.8 | singlet_S_dimension | — | — | 2.99772 | — | — | unavailable |
| 5 | 4.8 | stress_Tmn_gap | — | — | 6.18526 | — | — | window_mismatch |
| 5 | 4.8 | stress_Tmn_dimension | — | — | 3 | — | — | unavailable |
| 8 | 6.4 | E0 | 7.28836 | 4.7214 | 11.4044 | -4.11608 | -0.871792 | ok |
| 8 | 6.4 | m2_iso | 1.27713 | 0.419067 | 1.00715 | 0.269987 | 0.644257 | ok |
| 8 | 6.4 | alpha_qmc | 0.847685 | 0.177043 | 0.581074 | 0.266611 | 1.50591 | ok |
| 8 | 6.4 | so5_rel_anisotropy | 0.00604393 | 0.00742309 | 0 | 0.00604393 | 0.814207 | ok |
| 8 | 6.4 | phi_perp_gap | 1.19322 | 0.390341 | 1.00293 | 0.190292 | 0.487501 | ok |
| 8 | 6.4 | phi_perp_dimension | 0.98322 | 0.339203 | 0.582777 | 0.400443 | 1.18054 | ok |
| 8 | 6.4 | tensor_T_gap | — | — | 2.49917 | — | — | window_mismatch |
| 8 | 6.4 | tensor_T_dimension | — | — | 1.4522 | — | — | unavailable |
| 8 | 6.4 | dphi_gap | 2.82407 | 0.574271 | 2.89342 | -0.0693498 | -0.120761 | ok |
| 8 | 6.4 | dphi_dimension | 2.39504 | 0.706074 | 1.68129 | 0.713748 | 1.01087 | ok |
| 8 | 6.4 | current_J_gap | 2.33024 | 0.611448 | 3.4419 | -1.11166 | -1.81809 | ok |
| 8 | 6.4 | singlet_S_gap | — | — | 4.93123 | — | — | method_mismatch |
| 8 | 6.4 | singlet_S_dimension | — | — | 2.86541 | — | — | unavailable |
| 8 | 6.4 | stress_Tmn_gap | — | — | 5.16284 | — | — | window_mismatch |
| 8 | 6.4 | stress_Tmn_dimension | — | — | 2.99999 | — | — | unavailable |
| 12 | 8.0 | E0 | 12.5867 | 7.18345 | 14.2499 | -1.66325 | -0.23154 | ok |
| 12 | 8.0 | m2_iso | 0.773406 | 0.211891 | 0.7879 | -0.0144942 | -0.0684042 | ok |
| 12 | 8.0 | alpha_qmc | — | — | 0.636311 | — | — | unavailable |
| 12 | 8.0 | so5_rel_anisotropy | -0.00755697 | 0.0100221 | 0 | -0.00755697 | -0.754032 | ok |
| 12 | 8.0 | phi_perp_gap | 1.10523 | 0.108502 | 0.927079 | 0.178154 | 1.64194 | ok |
| 12 | 8.0 | phi_perp_dimension | — | — | 0.589911 | — | — | unavailable |
| 12 | 8.0 | tensor_T_gap | — | — | 2.3094 | — | — | window_mismatch |
| 12 | 8.0 | tensor_T_dimension | — | — | 1.4695 | — | — | unavailable |
| 12 | 8.0 | dphi_gap | — | — | 2.6424 | — | — | window_mismatch |
| 12 | 8.0 | dphi_dimension | — | — | 1.68139 | — | — | unavailable |
| 12 | 8.0 | current_J_gap | — | — | 3.14311 | — | — | window_mismatch |
| 12 | 8.0 | singlet_S_gap | — | — | 4.42526 | — | — | method_mismatch |
| 12 | 8.0 | singlet_S_dimension | — | — | 2.81584 | — | — | unavailable |
| 12 | 8.0 | stress_Tmn_gap | — | — | 4.71467 | — | — | window_mismatch |
| 12 | 8.0 | stress_Tmn_dimension | — | — | 3 | — | — | unavailable |

## Deep-projection stability

| N | Θ | Relative anisotropy | SE | Job 22008 at Θ=5 | Difference | Max log-det error | Max projector error |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 6.8 | 0.150457 | 0.0103755 | 0.1465 | 0.00395657 | 8.52651e-13 | 2.40834e-14 |
| 24 | 8 | 0.34643 | 0.0214054 | 0.3735 | -0.0270702 | 1.7053e-12 | 1.45801e-14 |
