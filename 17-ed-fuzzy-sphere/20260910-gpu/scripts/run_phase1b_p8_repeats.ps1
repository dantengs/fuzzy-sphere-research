[CmdletBinding()]
param(
  [switch]$DiagnosticDirty,
  [string]$JuliaExe=$env:PHASE1B_JULIA_EXE
)

$ErrorActionPreference='Stop'; Set-StrictMode -Version Latest
$root=(Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if ($root -match '^[A-Za-z]:\\$') { $root=$root+'.' }
$julia=$JuliaExe
$depot=Join-Path $root '.julia-depot'; $contract=Join-Path $root 'docs\ai\phase1b-p8-repeat-contract.json'
if ([string]::IsNullOrWhiteSpace($julia) -or -not (Test-Path -LiteralPath $julia)) { throw 'PHASE1B_JULIA_EXE must name the confirmed Julia runtime.' }
if (-not (Get-Command nvidia-smi -ErrorAction SilentlyContinue)) { throw 'nvidia-smi is required.' }
if ([string]::IsNullOrWhiteSpace($env:PHASE1B_ORIGINAL_WORKSPACE)) { throw 'PHASE1B_ORIGINAL_WORKSPACE is required; fail closed.' }
$originalRoot=(Resolve-Path -LiteralPath $env:PHASE1B_ORIGINAL_WORKSPACE).Path
$head=(& git -C $root rev-parse HEAD).Trim(); $branch=(& git -C $root branch --show-current).Trim(); $dirty=@(& git -C $root status --short)
if ([string]::IsNullOrWhiteSpace($head) -or [string]::IsNullOrWhiteSpace($branch)) { throw 'A named committed git HEAD is required.' }
if ((& git -C $originalRoot rev-parse HEAD).Trim() -ne $head) { throw 'Original and effective workspace HEAD differ.' }
if ($dirty.Count -and -not $DiagnosticDirty) { throw 'Clean committed HEAD required; use -DiagnosticDirty only for non-acceptance diagnostics.' }
$out=Join-Path $root ('results\phase1b-p8-repeats\'+(Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssfffZ')); New-Item -ItemType Directory -Force -Path $out | Out-Null
$contractHash=(Get-FileHash -Algorithm SHA256 $contract).Hash.ToLowerInvariant()
$env:JULIA_DEPOT_PATH=$depot; $env:JULIA_LOAD_PATH='@;@stdlib'; $env:JULIA_NUM_THREADS='1'; $env:CUDA_VISIBLE_DEVICES='0'; $env:PHASE1B_REPEAT_CONTRACT_SHA256=$contractHash
$sourceProbe=Join-Path $root 'scripts\write_phase1b_repeat_source_manifest.jl'; $sourceProbeOutput=Join-Path $out 'runtime_source_manifest.json'
$env:PHASE1B_SOURCE_MANIFEST_OUTPUT=$sourceProbeOutput
& $julia -g0 --startup-file=no --history-file=no "--project=$root" $sourceProbe
if($LASTEXITCODE -ne 0 -or -not (Test-Path -LiteralPath $sourceProbeOutput)){throw 'runtime source-manifest probe failed'}
$runtimeSources=Get-Content -Raw -LiteralPath $sourceProbeOutput | ConvertFrom-Json
$sourceManifest=@($runtimeSources.PSObject.Properties | ForEach-Object {[ordered]@{label=$_.Name;path=(Resolve-Path -LiteralPath $_.Value.path).Path;sha256=[string]$_.Value.sha256}})
$sourceManifestPaths=@('scripts\write_phase1b_repeat_source_manifest.jl','scripts\validate_o5_phase1b_p8_repeat_child.jl','scripts\validate_o5_phase1b_p8_repeat_aggregate.jl','scripts\run_phase1b_p8_repeats.ps1','schemas\phase1b_p8_repeat_child.schema.json','schemas\phase1b_p8_repeat_child_receipt.schema.json','schemas\phase1b_p8_repeat_aggregate.schema.json','schemas\phase1b_p8_repeat_receipt.schema.json')
$sourceManifest += @($sourceManifestPaths | ForEach-Object {$absolute=(Resolve-Path -LiteralPath (Join-Path $root $_)).Path;[ordered]@{label=('launcher:'+$_);path=$absolute;sha256=(Get-FileHash -Algorithm SHA256 $absolute).Hash.ToLowerInvariant()}})
function Assert-RepeatSourceState {
  if(((& git -C $root rev-parse HEAD).Trim() -ne $head) -or ((& git -C $root branch --show-current).Trim() -ne $branch)){ throw 'repeat source HEAD/branch changed' }
  if(-not $DiagnosticDirty -and @(& git -C $root status --short).Count -ne 0){ throw 'repeat source tree became dirty' }
  foreach($item in $sourceManifest){if(-not (Test-Path -LiteralPath $item.path)){throw "repeat source disappeared: $($item.path)"};$actual=(Get-FileHash -Algorithm SHA256 $item.path).Hash.ToLowerInvariant();if($actual -ne $item.sha256){throw "repeat source hash changed: $($item.path)"}}
  if((Get-FileHash -Algorithm SHA256 $contract).Hash.ToLowerInvariant() -ne $contractHash){throw 'repeat contract hash changed'}
}
$childScript=Join-Path $root 'scripts\validate_o5_phase1b_p8_repeat_child.jl'; $childReceipts=@(); $children=@(); $allChildrenPass=$true
function Normalize-GpuUuid([string]$Value) { $u=$Value.Trim().ToLowerInvariant(); if($u.StartsWith('gpu-')){$u=$u.Substring(4)}; return $u }
function Write-JsonUtf8NoBom([string]$Path, $Value, [int]$Depth=30) {
  $json=$Value|ConvertTo-Json -Depth $Depth
  [System.IO.File]::WriteAllText($Path,$json,(New-Object System.Text.UTF8Encoding($false)))
}
function Get-GpuSample([int]$TargetPid) {
  $lines=@(& nvidia-smi --query-gpu=uuid,name,memory.total,memory.used,utilization.gpu --format=csv,noheader,nounits 2>$null)
  if($lines.Count -ne 1 -or [string]::IsNullOrWhiteSpace($lines[0])){ return $null }; $p=$lines[0] -split ',\s*'; if($p.Count -ne 5){ return $null }
  $uuid=Normalize-GpuUuid $p[0]; $present=$false
  if($TargetPid -gt 0){foreach($line in @(& nvidia-smi --query-compute-apps=pid,gpu_uuid --format=csv,noheader,nounits 2>$null)){$q=$line -split ',\s*';$candidatePid=0;if($q.Count -eq 2 -and [int]::TryParse($q[0],[ref]$candidatePid) -and $candidatePid -eq $TargetPid -and (Normalize-GpuUuid $q[1]) -eq $uuid){$present=$true;break}}}
  [pscustomobject][ordered]@{timestamp_utc=(Get-Date).ToUniversalTime().ToString('o');device_uuid=$uuid;device_name=$p[1].Trim();pid=$TargetPid;target_pid_present=$present;total_mib=[double]$p[2];used_mib=[double]$p[3];utilization_percent=[double]$p[4]}
}
foreach($mode in @('analytic','default_like')) { foreach($repeat in 1..3) {
  Assert-RepeatSourceState
  $dir=Join-Path $out ("$mode-$repeat"); New-Item -ItemType Directory -Force -Path $dir | Out-Null
  $prelaunch=Get-GpuSample 0; if($null -eq $prelaunch){ throw 'nvidia-smi prelaunch sample unavailable' }
  $env:PHASE1B_REPEAT_MODE=$mode; $env:PHASE1B_REPEAT_INDEX=[string]$repeat; $env:PHASE1B_REPEAT_OUTPUT=$dir; $env:PHASE1B_EXTERNAL_USED_BYTES=[string][int64]([double]$prelaunch.used_mib*1MB)
  $stdout=Join-Path $dir 'stdout.log'; $stderr=Join-Path $dir 'stderr.log'; $args=@('-g0','--startup-file=no','--history-file=no',"`"--project=$root`"", "`"$childScript`"")
  $p=Start-Process -FilePath $julia -ArgumentList $args -RedirectStandardOutput $stdout -RedirectStandardError $stderr -PassThru -WindowStyle Hidden
  $processHandle=$p.Handle # Force WinPS 5.1 to retain a readable ExitCode after redirected execution.
  $p.Refresh(); $processStart=$p.StartTime.ToUniversalTime().ToString('o'); $baseline=Get-GpuSample $p.Id; if($null -eq $baseline){ throw 'nvidia-smi baseline unavailable' }
  $samples=@($baseline); while(-not $p.HasExited) { $s=Get-GpuSample $p.Id; if($null -ne $s){$samples += $s}; Start-Sleep -Milliseconds 200; $p.Refresh() }; $p.WaitForExit(); $p.Refresh(); $exitCodeValue=$p.ExitCode; if($null -eq $exitCodeValue){throw 'child exit code unavailable'}; $exitCode=[int]$exitCodeValue; $processEnd=(Get-Date).ToUniversalTime().ToString('o'); $finish=Get-GpuSample $p.Id; if($null -ne $finish){$samples += $finish}
  $peak=($samples|Measure-Object used_mib -Maximum).Maximum; $telemetry=[ordered]@{schema_version='phase1b-external-gpu-telemetry-v1';prelaunch_baseline=$prelaunch;baseline=$baseline;samples=$samples;sample_count=$samples.Count;peak_total_used_mib=$peak;limit_mib=(7.2*1024);pass=($samples.Count -ge 2 -and $peak -le 7.2*1024 -and @($samples|Where-Object {$_.device_uuid -ne $baseline.device_uuid -or $_.pid -ne $p.Id}).Count -eq 0 -and @($samples|Where-Object {$_.target_pid_present}).Count -ge 1)}
  $telemetryPath=Join-Path $dir 'external_gpu_telemetry.json'; Write-JsonUtf8NoBom $telemetryPath $telemetry 20
  $component=Join-Path $dir 'phase1b_p8_repeat_child.json'; $componentStatus='missing'; $componentSchema='missing'; $evidence=[ordered]@{}; $componentValid=$false
  if(Test-Path -LiteralPath $component){try{
    $co=Get-Content -Raw -LiteralPath $component|ConvertFrom-Json;$componentStatus=$co.status;$componentSchema=$co.schema_version
    if($componentStatus -eq 'computed_unvalidated' -and $componentSchema -eq 'phase1b-p8-repeat-child-v1'){
      $row=$co.row; $componentUuid=Normalize-GpuUuid ([string]$co.repeat_identity.cuda_uuid)
      $componentValid=($co.mode -eq $mode -and [int]$co.repeat_index -eq $repeat -and $co.backend_id -eq 'fuzzified-1.3.0-cuda-cusparse-krylovkit-blocklanczos-adapter-fp64-v1' -and $co.namespace -eq 'phase1b/o5-vector-highest-weight-v1/blocklanczos-cusparse-fp64-v1/repeats-v1' -and @($co.input_identity.PSObject.Properties).Count -gt 0 -and @($co.memory_preflight.PSObject.Properties).Count -gt 0 -and $row.block_size -eq 8 -and $row.status -eq 'computed_unvalidated' -and [double]$row.cpu.raw_max_h_residual -le 1e-6 -and [double]$row.gpu.raw_max_h_residual -le 1e-6 -and [double]$row.cpu.raw_gram_operator_norm -le 1e-10 -and [double]$row.gpu.raw_gram_operator_norm -le 1e-10 -and [int]$co.repeat_identity.pid -eq $p.Id -and [string]$co.repeat_identity.julia_process_identity -eq "julia-pid-$($p.Id)" -and $componentUuid -eq $baseline.device_uuid)
      $evidenceComplete=$true
      foreach($name in @('cpu','gpu','cpu_raw','gpu_raw','cpu_oversolve','gpu_oversolve')){$claim=$co.published_evidence.$name;$file=Join-Path $dir (Split-Path -Leaf $claim.path);$actual=if(Test-Path $file){(Get-FileHash -Algorithm SHA256 $file).Hash.ToLowerInvariant()}else{''};if([string]::IsNullOrWhiteSpace($actual)){$evidenceComplete=$false;$componentValid=$false}else{$evidence[$name]=$actual;if($actual -ne $claim.sha256){$componentValid=$false}}}
      if(-not $evidenceComplete){$componentStatus='computed_incomplete'}
    } elseif($componentStatus -ne 'failed' -or $componentSchema -ne 'phase1b-p8-repeat-child-v1') {
      throw 'component status/schema is not recognized'
    }
   }catch{$componentStatus='unreadable';$componentSchema='unreadable';$evidence=[ordered]@{};$componentValid=$false}}
  $childPass=($exitCode -eq 0 -and $telemetry.pass -and $componentStatus -eq 'computed_unvalidated' -and $componentSchema -eq 'phase1b-p8-repeat-child-v1' -and $componentValid)
  $processIdentity=[ordered]@{pid=$p.Id;started_utc=$processStart;ended_utc=$processEnd;julia_process_identity="julia-pid-$($p.Id)";cuda_uuid=$baseline.device_uuid}
  $child=[ordered]@{schema_version='phase1b-p8-repeat-child-receipt-v1';status=if($childPass){'computed_unvalidated'}else{'failed'};mode=$mode;repeat_index=$repeat;exit_code=$exitCode;component_relative_path='phase1b_p8_repeat_child.json';component_sha256=if(Test-Path $component){(Get-FileHash -Algorithm SHA256 $component).Hash.ToLowerInvariant()}else{''};component_schema=$componentSchema;component_status=$componentStatus;evidence_sha256=$evidence;telemetry_relative_path='external_gpu_telemetry.json';telemetry_sha256=(Get-FileHash -Algorithm SHA256 $telemetryPath).Hash.ToLowerInvariant();telemetry=$telemetry;stdout_sha256=(Get-FileHash -Algorithm SHA256 $stdout).Hash.ToLowerInvariant();stderr_sha256=(Get-FileHash -Algorithm SHA256 $stderr).Hash.ToLowerInvariant();contract_sha256=$contractHash;original_workspace_path=$originalRoot;effective_launch_workspace_path=$root;process_identity=$processIdentity}
  $receipt=Join-Path $dir 'child_receipt.json'; Write-JsonUtf8NoBom $receipt $child 30; $childReceipts += $receipt; $children += $child; if(-not $childPass){$allChildrenPass=$false}
} }
$distinctPids=@($children | ForEach-Object {$_.process_identity.pid} | Sort-Object -Unique)
$distinctProcessIds=@($children | ForEach-Object {$_.process_identity.julia_process_identity} | Sort-Object -Unique)
$distinctUuids=@($children | ForEach-Object {$_.process_identity.cuda_uuid} | Sort-Object -Unique)
if($distinctPids.Count -ne 6 -or $distinctProcessIds.Count -ne 6 -or $distinctUuids.Count -ne 1){$allChildrenPass=$false}
$aggregatePath=Join-Path $out 'phase1b_p8_repeat_aggregate.json'; $aggregateExit=1
Assert-RepeatSourceState
if($allChildrenPass) { $env:PHASE1B_REPEAT_CHILD_RECEIPTS=($childReceipts -join ';'); $env:PHASE1B_REPEAT_OUTPUT=$out; $aggregate=Join-Path $root 'scripts\validate_o5_phase1b_p8_repeat_aggregate.jl'; & $julia -g0 --startup-file=no --history-file=no "--project=$root" $aggregate; $aggregateExit=$LASTEXITCODE }
Assert-RepeatSourceState
$finalStatus=if($DiagnosticDirty -or -not $allChildrenPass -or $aggregateExit -ne 0){'failed'}else{'computed_unvalidated'}
$receipt=[ordered]@{schema_version='phase1b-p8-repeat-receipt-v1';status=$finalStatus;diagnostic_dirty=[bool]$DiagnosticDirty;backend_id='fuzzified-1.3.0-cuda-cusparse-krylovkit-blocklanczos-adapter-fp64-v1';namespace='phase1b/o5-vector-highest-weight-v1/blocklanczos-cusparse-fp64-v1/repeats-v1';contract_sha256=$contractHash;git_head=$head;git_branch=$branch;git_status=@(& git -C $root status --short);original_workspace_path=$originalRoot;effective_launch_workspace_path=$root;children=$children;child_receipt_bindings=@($childReceipts|ForEach-Object{[ordered]@{path=$_;sha256=(Get-FileHash -Algorithm SHA256 $_).Hash.ToLowerInvariant()}});aggregate_path=$aggregatePath;aggregate_sha256=if(Test-Path $aggregatePath){(Get-FileHash -Algorithm SHA256 $aggregatePath).Hash.ToLowerInvariant()}else{''};aggregate_exit_code=$aggregateExit;source_paths=$sourceManifest}
Write-JsonUtf8NoBom (Join-Path $out 'phase1b_p8_repeat_receipt.json') $receipt 30
if($finalStatus -ne 'computed_unvalidated'){exit 1}
