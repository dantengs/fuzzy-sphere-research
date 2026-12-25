# 用 Tcc v0.2.7（本机工作树，不改代码）在旧版本用过的耦合 g 上重算谱，作为同 g 对照。输出写到审查目录。
$A = 'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\compare\local_tcc_legacy_g'
$J = 'E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe'
$B = 'C:\Users\researcher\.codex\worktrees\_tcc_bridge\work'
$T = 'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\scripts\tcc_v027_copy\Tcc_v0.0.1'  # 与集群 code_v027 逐文件核对过；工作树的 .git 指向失效路径，所以用副本
$env:JULIA_DEPOT_PATH = "$B\depot;E:\CodeXFiles\fuzzy sphere技术学习\.julia-depot"
$env:OMP_NUM_THREADS = '1'
$env:JULIA_PKG_PRECOMPILE_AUTO = '0'
New-Item -ItemType Directory -Force $A | Out-Null
$grid = @(
  @(5,'0.8617',30), @(5,'0.8645',30), @(5,'0.86429',30),
  @(6,'0.8617',40), @(6,'0.9',40), @(6,'0.9437',40), @(6,'0.95',40),
  @(7,'0.8717',60), @(7,'0.9437',60),
  @(8,'0.8904',80), @(8,'0.9',80), @(8,'0.9437',80),
  @(9,'0.915',120)
)
foreach ($x in $grid) {
  $N = $x[0]; $g = $x[1]; $nev = $x[2]
  $d = "$A\N${N}_g$g"; if (Test-Path "$d\log.txt") { Remove-Item "$d" -Recurse -Force }
  if (Test-Path "$d\DONE") { continue }
  New-Item -ItemType Directory -Force $d | Out-Null
  $out = "$d\run".Replace('\', '/')
  $toml = @"
[run]
N = $N
g = $g
out = "$out"
[basis]
segment_checkpoint = ""
[spectrum]
lmax = 4
blocks = "all"
nev = $nev
exchange = true
parity = "both"
tol = 1e-10
residency = "all"
[threads]
native = 8
tile = 64
[targets]
initial_nev = $nev
max_nev = 4000
guard = 1e-5
source_delta_max = 6.2
[kk]
cache = "$out/kkcache"
[ope]
half = true
"@
  [IO.File]::WriteAllText("$d\run.toml", $toml, (New-Object Text.UTF8Encoding($false)))
  $t0 = Get-Date
  & $J --startup-file=no "--project=$B\v005\env" --threads=24 "$T\bin\tcc.jl" "$d\run.toml" basis spectrum targets kk ope summary 2>&1 | ForEach-Object { "$_" } | Out-File "$d\log.txt" -Encoding utf8
  $sec = ((Get-Date) - $t0).TotalSeconds
  if (Test-Path "$d\run\spectrum.tsv") { "ok sec=$sec" | Out-File "$d\DONE" -Encoding utf8 }
  "N=$N g=$g sec=$sec spectrum=$(Test-Path "$d\run\spectrum.tsv")" | Out-File "$A\progress.log" -Append -Encoding utf8
}
"ALL_DONE" | Out-File "$A\progress.log" -Append -Encoding utf8
