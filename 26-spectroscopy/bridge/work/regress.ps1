param([string]$Ver, [string]$Golden = "", [int]$Th = 10, [string]$Ns = "4,5,6")
$J = "E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe"
$B = "C:\Users\researcher\.codex\worktrees\_tcc_bridge\work"
$env:JULIA_DEPOT_PATH = "$B\depot;E:\CodeXFiles\fuzzy sphere技术学习\.julia-depot"
$script = "$B\code\$Ver\Tcc_v0.0.1\test\regress.jl"
$procs = @()
foreach ($n in $Ns.Split(",")) {
  $out = "$B\reg\$Ver\N$n"; New-Item -ItemType Directory -Force -Path $out | Out-Null
  $a = @("--startup-file=no", "--project=$B\v005\env", "--threads=$Th", "`"$script`"", $n, "`"$out`"")
  if ($Golden -ne "") { $a += "`"$B\reg\$Golden\N$n`"" }
  $procs += Start-Process -FilePath $J -ArgumentList $a -NoNewWindow -PassThru -RedirectStandardOutput "$out\log.txt" -RedirectStandardError "$out\err.txt"
}
$t0 = Get-Date
$procs | Wait-Process
foreach ($n in $Ns.Split(",")) { "=== N$n"; Get-Content "$B\reg\$Ver\N$n\log.txt" -Tail 12; Get-Content "$B\reg\$Ver\N$n\err.txt" -Tail 8 }
"wall_s=" + ((Get-Date) - $t0).TotalSeconds
