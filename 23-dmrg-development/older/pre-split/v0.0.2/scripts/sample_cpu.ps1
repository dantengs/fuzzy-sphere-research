param([int]$Seconds=20, [string]$Output='')
$ErrorActionPreference='Stop'
if($Seconds -lt 1 -or $Seconds -gt 60){throw 'Sample duration must be 1 to 60 seconds.'}
$root=Split-Path $PSScriptRoot -Parent
$logical=[Environment]::ProcessorCount
$started=[DateTime]::UtcNow.ToString('o')
$before=@{}
Get-Process julia -ErrorAction SilentlyContinue | ForEach-Object {
    $before[$_.Id]=@{cpu=$_.CPU; started=$_.StartTime.ToUniversalTime().Ticks}
}
$timer=[Diagnostics.Stopwatch]::StartNew()
Start-Sleep -Seconds $Seconds
$after=@(Get-Process julia -ErrorAction SilentlyContinue | ForEach-Object {
    [pscustomobject]@{Id=$_.Id; CPU=$_.CPU; StartTime=$_.StartTime; WorkingSet64=$_.WorkingSet64}
})
$elapsed=$timer.Elapsed.TotalSeconds
$records=@(Get-ChildItem -LiteralPath (Join-Path $root 'results') -Filter process.json -Recurse | ForEach-Object {
    try {Get-Content -LiteralPath $_.FullName -Raw | ConvertFrom-Json} catch {}
})
$rows=@($after | ForEach-Object {
    $proc=$_
    if($before.ContainsKey($proc.Id) -and $before[$proc.Id].started -eq $proc.StartTime.ToUniversalTime().Ticks){
        $cores=($proc.CPU-$before[$proc.Id].cpu)/$elapsed
        $meta=@($records | Where-Object {
            $_.pid -eq $proc.Id -and [math]::Abs(([DateTimeOffset]$_.started_utc).UtcDateTime.Subtract($proc.StartTime.ToUniversalTime()).TotalSeconds) -lt 5
        }) | Select-Object -Last 1
        [pscustomobject]@{pid=$proc.Id; average_logical_cores=$cores;
            machine_percent=100*$cores/$logical; working_set_bytes=$proc.WorkingSet64;
            configured_threads=$meta.threads; config=$meta.config; entry_point=$meta.entry_point}
    }
})
$total=($rows | Measure-Object -Property average_logical_cores -Sum).Sum
$report=[ordered]@{started_utc=$started; elapsed_seconds=$elapsed; logical_processors=$logical;
    total_average_logical_cores=$total; total_machine_percent=100*$total/$logical;
    scope='Julia processes alive throughout the sample; includes optimization and validation. Occupancy is not parallel speedup.';
    processes=$rows}
$json=$report | ConvertTo-Json -Depth 5
if($Output){$json | Set-Content -LiteralPath $Output -Encoding utf8}
$json
