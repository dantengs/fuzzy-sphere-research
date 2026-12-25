param([string]$Script, [string]$ArgList = "", [int]$Th = 4, [string]$Log = "")
$J = "E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe"
$B = "C:\Users\researcher\.codex\worktrees\_tcc_bridge\work"
$env:JULIA_DEPOT_PATH = "$B\depot;E:\CodeXFiles\fuzzy sphere技术学习\.julia-depot"
$a = @("--startup-file=no", "--project=$B\v005\env", "--threads=$Th", "`"$B\$Script`"") + ($ArgList.Split(" ") | Where-Object { $_ -ne "" })
if ($Log -eq "") { & $J @a 2>&1 | ForEach-Object { "$_" } }
else { Start-Process -FilePath $J -ArgumentList $a -NoNewWindow -PassThru -RedirectStandardOutput "$B\$Log.out" -RedirectStandardError "$B\$Log.err" }
