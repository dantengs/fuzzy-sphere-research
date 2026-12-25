param([Parameter(Mandatory=$true)][string]$Config,
 [Parameter(Mandatory=$true)][string]$MonitorDir,
 [string]$Julia='E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7\bin\julia.exe',
 [string]$Project='', [string]$EntryPoint='', [string]$Depot='', [int]$Threads=4)
$ErrorActionPreference='Stop'
$projectDir=Split-Path $PSScriptRoot -Parent
$versionDir=$projectDir
if($Project){$projectDir=[IO.Path]::GetFullPath($Project)}
if(!$EntryPoint){$EntryPoint=Join-Path $PSScriptRoot 'run.jl'}
$entryPath=[IO.Path]::GetFullPath($EntryPoint)
$monitorPath=[IO.Path]::GetFullPath($MonitorDir)
New-Item -ItemType Directory -Force -Path $monitorPath | Out-Null
$env:JULIA_DEPOT_PATH=if($Depot){$Depot}else{"$(Split-Path $versionDir -Parent)\depot;C:\Users\researcher\AppData\Local\Temp\codex-o5-dmrg-depot-20260829;E:\CodeXFiles\fuzzy sphere计算优化\.julia-depot"}
$env:JULIA_NUM_PRECOMPILE_TASKS='2'
Add-Type -TypeDefinition @'
using System;
using System.Runtime.InteropServices;
public static class DqcpMemory {
 [StructLayout(LayoutKind.Sequential)] public struct Counters {
  public uint cb, PageFaultCount;
  public UIntPtr PeakWorkingSetSize, WorkingSetSize, QuotaPeakPagedPoolUsage,
   QuotaPagedPoolUsage, QuotaPeakNonPagedPoolUsage, QuotaNonPagedPoolUsage,
   PagefileUsage, PeakPagefileUsage, PrivateUsage;
 }
 [DllImport("psapi.dll", SetLastError=true)] public static extern bool GetProcessMemoryInfo(
  IntPtr process, ref Counters counters, uint size);
}
'@
$info=[Diagnostics.ProcessStartInfo]::new()
$info.FileName=$Julia
$info.WorkingDirectory=$versionDir
$info.UseShellExecute=$false
$info.CreateNoWindow=$true
$info.WindowStyle=[Diagnostics.ProcessWindowStyle]::Hidden
$info.RedirectStandardOutput=$true
$info.RedirectStandardError=$true
foreach($a in @('--startup-file=no',"--threads=$Threads","--project=$projectDir",$entryPath,([IO.Path]::GetFullPath($Config)))) { $info.ArgumentList.Add($a) }
$proc=[Diagnostics.Process]::new();$proc.StartInfo=$info
$clock=[Diagnostics.Stopwatch]::StartNew()
[void]$proc.Start();$processHandle=$proc.Handle
$outStream=[IO.FileStream]::new((Join-Path $monitorPath 'stdout.log'),[IO.FileMode]::Create,[IO.FileAccess]::Write,[IO.FileShare]::ReadWrite,1,[IO.FileOptions]::Asynchronous)
$errStream=[IO.FileStream]::new((Join-Path $monitorPath 'stderr.log'),[IO.FileMode]::Create,[IO.FileAccess]::Write,[IO.FileShare]::ReadWrite,1,[IO.FileOptions]::Asynchronous)
$stdoutTask=$proc.StandardOutput.BaseStream.CopyToAsync($outStream)
$stderrTask=$proc.StandardError.BaseStream.CopyToAsync($errStream)
@{pid=$proc.Id;started_utc=[DateTime]::UtcNow.ToString('o');config=[IO.Path]::GetFullPath($Config);entry_point=$entryPath;threads=$Threads} | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $monitorPath 'process.json') -Encoding utf8
$peakWS=0L;$peakCommit=0L;$peakPrivateSample=0L;$samples=0;$lastQuery=$false
$trace=[Collections.Generic.List[object]]::new()
do {
 $counter=[DqcpMemory+Counters]::new();$size=[Runtime.InteropServices.Marshal]::SizeOf($counter);$counter.cb=$size
 $lastQuery=[DqcpMemory]::GetProcessMemoryInfo($processHandle,[ref]$counter,$size)
 if($lastQuery) {
  $peakWS=[Math]::Max($peakWS,[long]$counter.PeakWorkingSetSize.ToUInt64())
  $peakCommit=[Math]::Max($peakCommit,[long]$counter.PeakPagefileUsage.ToUInt64())
  $peakPrivateSample=[Math]::Max($peakPrivateSample,[long]$counter.PrivateUsage.ToUInt64())
  $samples++
  if($samples%5 -eq 0) { $sample=[pscustomobject]@{seconds=$clock.Elapsed.TotalSeconds;working_set_bytes=$counter.WorkingSetSize.ToUInt64();private_bytes=$counter.PrivateUsage.ToUInt64();peak_working_set_bytes=$peakWS;cpu_seconds=$proc.TotalProcessorTime.TotalSeconds};$trace.Add($sample);$sample | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $monitorPath 'memory_live.json') -Encoding utf8 }
 }
 if(!$proc.HasExited){Start-Sleep -Milliseconds 200}
} while(!$proc.HasExited)
$proc.WaitForExit();$clock.Stop()
$counter=[DqcpMemory+Counters]::new();$size=[Runtime.InteropServices.Marshal]::SizeOf($counter);$counter.cb=$size
$finalQuery=[DqcpMemory]::GetProcessMemoryInfo($processHandle,[ref]$counter,$size)
if($finalQuery){
 $peakWS=[Math]::Max($peakWS,[long]$counter.PeakWorkingSetSize.ToUInt64())
 $peakCommit=[Math]::Max($peakCommit,[long]$counter.PeakPagefileUsage.ToUInt64())
}
$stdoutTask.GetAwaiter().GetResult();$stderrTask.GetAwaiter().GetResult()
$outStream.Dispose();$errStream.Dispose()
$result=[ordered]@{scope='Julia main numerical process; excludes separate precompilation and other concurrent processes';pid=$proc.Id;exit_code=$proc.ExitCode;wall_seconds=$clock.Elapsed.TotalSeconds;cpu_seconds=$proc.TotalProcessorTime.TotalSeconds;peak_working_set_bytes=$peakWS;peak_pagefile_commit_bytes=$peakCommit;peak_private_sample_bytes=$peakPrivateSample;sampling_interval_ms=200;samples=$samples;final_os_query_succeeded=$finalQuery;config=[IO.Path]::GetFullPath($Config);julia=$Julia;measured_utc=[DateTime]::UtcNow.ToString('o')}
$result['project']=$projectDir;$result['entry_point']=$entryPath
$result | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $monitorPath 'memory.json') -Encoding utf8
$trace | Export-Csv -NoTypeInformation -LiteralPath (Join-Path $monitorPath 'memory_trace.csv') -Encoding utf8
$result | ConvertTo-Json
exit $proc.ExitCode
