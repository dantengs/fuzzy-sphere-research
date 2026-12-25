# 第三方复核入口（v3）

| 文件 | 用途 |
|---|---|
| `protocol.md` | 冻结的规则：降算符族、覆盖、门槛、有效性门、预检修订 |
| `run.py` | `freeze` 记录哈希；`run` 做分析，写 `results/` |
| `test_v3.py` | 合成数据测试：P 漏入、窗口精确性、对易子精确补齐、跨 Casimir 门 |
| `summarize.py` | 冻结后汇总，并与 v2 公共态逐位对照 |
| `freeze.json` | 代码、协议、测试、32 个输入文件和外部阈值文件的 SHA-256（按相对路径） |
| `audit/preflight/` | 首份冻结与代码；首跑在跨 Casimir 检查处停止，未写结果 |

输入只需原盲分析目录下的 `inputs/kk/N12`、`inputs/physics/N12/parity.csv` 和 `threshold_from_raw.json`。冻结文件按相对路径核对哈希，换机器复跑无需修改冻结文件。

## 本机复跑

在本目录运行以下 PowerShell 命令。已验证环境为 NumPy 2.2.6、pandas 2.3.3。

```powershell
$base = 'X:/research/fuzzy sphere计算事务'
$old = Join-Path $base 'N12_latest_blind_20261028'
$py = Join-Path $base 'N12_blind_dual_gate_20261025/.venv/Scripts/python.exe'
$out = Join-Path ([IO.Path]::GetTempPath()) ('n12-v3-' + [guid]::NewGuid())
$env:OPENBLAS_NUM_THREADS = '1'
& $py -X utf8 -B test_v3.py
& $py -X utf8 -B run.py run "$old/inputs" "$old/threshold_from_raw.json" --output $out
& $py -X utf8 -B summarize.py --results $out
```

然后把 `$out` 下的 `states.csv`、`modes.csv`、`sectors.csv`、`anchors.json` 与 `results/` 对比，或核对 `results/receipt.json` 中的哈希。

## 建议检查

1. `results/anchors.json` 中 `method_valid` 为 true，J、T 的 Δ 与 2、3 一致，且判为 robust。
2. `summary.json` 的 `v2_max_abs_diff` 应在 \(10^{-14}\) 量级：公共态的对角 \(K^2\) 与源空间无关。
3. 任取一态，手算 \(\sum_{l_f}\frac{2l_f+1}{2l_s+1}\sum_t f_w(\omega)^2M_{ts}^2\)，与 `*_k2` 列比较；\(f_w\) 的定义见 `lowering_weight`。
