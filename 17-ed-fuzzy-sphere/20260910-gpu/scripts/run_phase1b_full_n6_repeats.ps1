[CmdletBinding()]
param(
  [string]$JuliaExe=$env:FULLN6_JULIA_EXE
)

$ErrorActionPreference='Stop'
Set-StrictMode -Version Latest

$BackendId='fuzzified-1.3.0-cuda-cusparse-krylovkit-blocklanczos-adapter-fp64-v1'
$Namespace='phase1b/o5-vector-highest-weight-v1/blocklanczos-cusparse-fp64-v1/full-n6-repeats-v1'
$ComponentSchema='phase1b-full-n6-repeat-child-v1'
$ChildReceiptSchema='phase1b-full-n6-repeat-child-receipt-v1'
$SectorAggregateSchema='phase1b-full-n6-repeat-sector-aggregate-v1'
$TopAggregateSchema='phase1b-full-n6-repeat-aggregate-v1'
$FinalReceiptSchema='phase1b-full-n6-repeat-receipt-v1'
$SourceManifestSchema='phase1b-full-n6-source-manifest-v1'
$TelemetrySchema='phase1b-full-n6-external-gpu-telemetry-v1'
$Phase1ContractSha256='fc1c6e6cda1ce2bb6138eda8c2fc4fae971bdfcd3d3e13826e576e720c241c9d'
$GpuMemoryLimitMiB=7372.8
$Sectors=@('00p','00m','10p','10m','20p','20m','11m')
$Modes=@('analytic','default_like')
$EvidenceLeaves=[ordered]@{
  cpu_published='cpu_published.o5n6'
  gpu_published='gpu_published.o5n6'
  cpu_raw='cpu_raw.o5n6'
  gpu_raw='gpu_raw.o5n6'
  cpu_oversolve='cpu_oversolve.o5n6os'
  gpu_oversolve='gpu_oversolve.o5n6os'
}

function Write-JsonUtf8NoBom([string]$Path, $Value, [int]$Depth=40) {
  $json=$Value | ConvertTo-Json -Depth $Depth
  [System.IO.File]::WriteAllText($Path,$json,(New-Object System.Text.UTF8Encoding($false)))
}

function Read-JsonUtf8NoBom([string]$Path) {
  $bytes=[System.IO.File]::ReadAllBytes($Path)
  if($bytes.Length -ge 3 -and $bytes[0] -eq 0xef -and $bytes[1] -eq 0xbb -and $bytes[2] -eq 0xbf) {
    throw "UTF-8 BOM is prohibited: $Path"
  }
  $utf8=New-Object System.Text.UTF8Encoding($false,$true)
  $text=$utf8.GetString($bytes)
  return ($text | ConvertFrom-Json -DateKind String)
}

function Assert-JsonSchema([string]$JsonPath,[string]$SchemaPath) {
  $json=[System.IO.File]::ReadAllText($JsonPath,(New-Object System.Text.UTF8Encoding($false,$true)))
  $valid=$json | Test-Json -SchemaFile $SchemaPath -ErrorAction Stop
  if(-not $valid) {throw "JSON schema validation failed: $JsonPath"}
}

function Get-Sha256([string]$Path) {
  return (Get-FileHash -Algorithm SHA256 -LiteralPath $Path).Hash.ToLowerInvariant()
}

function Invoke-GitLines([string]$WorkTree,[string[]]$GitArguments) {
  $lines=@(& git -C $WorkTree @GitArguments)
  if($LASTEXITCODE -ne 0) {
    throw "Git command failed in ${WorkTree}: git $($GitArguments -join ' ')"
  }
  return $lines
}

function Get-GitScalar([string]$WorkTree,[string[]]$GitArguments) {
  $lines=@(Invoke-GitLines -WorkTree $WorkTree -GitArguments $GitArguments)
  if($lines.Count -ne 1) {
    throw "Git command did not return exactly one line in ${WorkTree}: git $($GitArguments -join ' ')"
  }
  return ([string]$lines[0]).Trim()
}

function Test-SamePath([string]$Left,[string]$Right) {
  return [System.StringComparer]::OrdinalIgnoreCase.Equals(
    [System.IO.Path]::GetFullPath($Left),
    [System.IO.Path]::GetFullPath($Right)
  )
}

function Assert-NotReparsePoint([string]$Path) {
  $item=Get-Item -Force -LiteralPath $Path
  if(($item.Attributes -band [System.IO.FileAttributes]::ReparsePoint) -ne 0) {
    throw "Reparse-point evidence path is prohibited: $Path"
  }
}

function Assert-DirectDirectory([string]$Path,[string]$ExpectedParent,[string]$ExpectedLeaf) {
  $resolved=(Resolve-Path -LiteralPath $Path).Path
  $parent=[System.IO.Directory]::GetParent($resolved).FullName
  if(-not (Test-SamePath $parent $ExpectedParent) -or (Split-Path -Leaf $resolved) -cne $ExpectedLeaf) {
    throw "Directory is not at its expected direct path: $Path"
  }
  Assert-NotReparsePoint $resolved
  return $resolved
}

function Assert-DirectFile([string]$Path,[string]$ExpectedParent,[string]$ExpectedLeaf) {
  $resolved=(Resolve-Path -LiteralPath $Path).Path
  $parent=Split-Path -Parent $resolved
  if(-not (Test-SamePath $parent $ExpectedParent) -or (Split-Path -Leaf $resolved) -cne $ExpectedLeaf) {
    throw "File is not at its expected direct path: $Path"
  }
  Assert-NotReparsePoint $resolved
  return $resolved
}

function Normalize-GpuUuid([string]$Value) {
  $uuid=$Value.Trim().ToLowerInvariant()
  if($uuid.StartsWith('gpu-')) {$uuid=$uuid.Substring(4)}
  return $uuid
}

function Get-GpuSample([int]$TargetPid) {
  $lines=@(& nvidia-smi --query-gpu=uuid,name,memory.total,memory.used,utilization.gpu --format=csv,noheader,nounits 2>$null)
  if($lines.Count -ne 1 -or [string]::IsNullOrWhiteSpace($lines[0])) {return $null}
  $fields=$lines[0] -split ',\s*'
  if($fields.Count -ne 5) {return $null}
  $uuid=Normalize-GpuUuid $fields[0]
  $targetPresent=$false
  if($TargetPid -gt 0) {
    foreach($line in @(& nvidia-smi --query-compute-apps=pid,gpu_uuid --format=csv,noheader,nounits 2>$null)) {
      $processFields=$line -split ',\s*'
      $candidatePid=0
      if($processFields.Count -eq 2 -and
         [int]::TryParse($processFields[0],[ref]$candidatePid) -and
         $candidatePid -eq $TargetPid -and
         (Normalize-GpuUuid $processFields[1]) -eq $uuid) {
        $targetPresent=$true
        break
      }
    }
  }
  return [pscustomobject][ordered]@{
    timestamp_utc=(Get-Date).ToUniversalTime().ToString('o')
    device_uuid=$uuid
    device_name=$fields[1].Trim()
    pid=$TargetPid
    target_pid_present=$targetPresent
    total_mib=[double]$fields[2]
    used_mib=[double]$fields[3]
    utilization_percent=[double]$fields[4]
  }
}

function Test-ProcessIdentity($Candidate,$Expected,[bool]$RequireExactKeys=$true) {
  if($null -eq $Candidate) {return $false}
  if($RequireExactKeys) {
    $actualKeys=@($Candidate.PSObject.Properties.Name | Sort-Object)
    $expectedKeys=@('cuda_uuid','ended_utc','invocation_uuid','pid','started_utc')
    if(($actualKeys -join '|') -cne ($expectedKeys -join '|')) {return $false}
  }
  return (
    [int]$Candidate.pid -eq [int]$Expected.pid -and
    [string]$Candidate.started_utc -ceq [string]$Expected.started_utc -and
    [string]$Candidate.ended_utc -ceq [string]$Expected.ended_utc -and
    [string]$Candidate.invocation_uuid -ceq [string]$Expected.invocation_uuid -and
    (Normalize-GpuUuid ([string]$Candidate.cuda_uuid)) -ceq (Normalize-GpuUuid ([string]$Expected.cuda_uuid))
  )
}

$root=(Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if($root -match '^[A-Za-z]:\\$') {$root=$root+'.'}
$julia=$JuliaExe
$depot=Join-Path $root '.julia-depot'
$contract=Join-Path $root 'docs\ai\phase1b-full-n6-repeat-contract.json'
$phase1Contract=Join-Path $root 'docs\ai\phase1-o5-contract.json'
$childSchemaPath=Join-Path $root 'schemas\phase1b_full_n6_repeat_child.schema.json'
$childReceiptSchemaPath=Join-Path $root 'schemas\phase1b_full_n6_repeat_child_receipt.schema.json'
$sectorAggregateSchemaPath=Join-Path $root 'schemas\phase1b_full_n6_repeat_sector_aggregate.schema.json'
$topAggregateSchemaPath=Join-Path $root 'schemas\phase1b_full_n6_repeat_aggregate.schema.json'
$finalReceiptSchemaPath=Join-Path $root 'schemas\phase1b_full_n6_repeat_receipt.schema.json'

if([string]::IsNullOrWhiteSpace($julia) -or -not (Test-Path -LiteralPath $julia -PathType Leaf)) {
  throw 'FULLN6_JULIA_EXE must name the confirmed Julia runtime.'
}
if(-not (Get-Command nvidia-smi -ErrorAction SilentlyContinue)) {throw 'nvidia-smi is required.'}
if([string]::IsNullOrWhiteSpace($env:FULLN6_ORIGINAL_WORKSPACE)) {
  throw 'FULLN6_ORIGINAL_WORKSPACE is required; fail closed.'
}
$originalRoot=(Resolve-Path -LiteralPath $env:FULLN6_ORIGINAL_WORKSPACE).Path
$head=Get-GitScalar -WorkTree $root -GitArguments @('rev-parse','HEAD')
$branch=Get-GitScalar -WorkTree $root -GitArguments @('branch','--show-current')
$originalHead=Get-GitScalar -WorkTree $originalRoot -GitArguments @('rev-parse','HEAD')
$dirty=@(Invoke-GitLines -WorkTree $root -GitArguments @('status','--short'))
$originalDirty=@(Invoke-GitLines -WorkTree $originalRoot -GitArguments @('status','--short'))
if($head -cnotmatch '^[0-9a-f]{40}$' -or [string]::IsNullOrWhiteSpace($branch)) {
  throw 'A named committed git HEAD is required.'
}
if($originalHead -cne $head) {throw 'Original and effective workspace HEAD differ.'}
if($dirty.Count -ne 0 -or $originalDirty.Count -ne 0) {throw 'Clean original and effective workspaces are required.'}

$contractHash=Get-Sha256 $contract
$phase1ContractHash=Get-Sha256 $phase1Contract
if($phase1ContractHash -cne $Phase1ContractSha256) {throw 'Frozen Phase 1 O(5) contract hash mismatch.'}

$env:JULIA_DEPOT_PATH=$depot
$env:JULIA_LOAD_PATH='@;@stdlib'
$env:JULIA_NUM_THREADS='1'
$env:CUDA_VISIBLE_DEVICES='0'
$runnerOwnedEnvironment=@(
  'FULLN6_FINAL_RECEIPT_VALIDATE','FULLN6_SOURCE_MANIFEST_OUTPUT',
  'FULLN6_SOURCE_MANIFEST_PATH','FULLN6_SOURCE_MANIFEST_SHA256','FULLN6_RUN_ROOT',
  'FULLN6_CONTRACT_SHA256','FULLN6_PHASE1_O5_CONTRACT_SHA256','FULLN6_EFFECTIVE_WORKSPACE',
  'FULLN6_SECTOR','FULLN6_MODE','FULLN6_REPEAT_INDEX','FULLN6_INVOCATION_UUID',
  'FULLN6_STARTED_UTC','FULLN6_OUTPUT','FULLN6_EXTERNAL_USED_BYTES',
  'FULLN6_CHILD_RECEIPTS','FULLN6_SECTOR_AGGREGATES',
  'FULLN6_GIT_HEAD','FULLN6_GIT_BRANCH','FULLN6_GIT_CLEAN'
)
foreach($name in $runnerOwnedEnvironment) {
  Remove-Item -LiteralPath ('Env:'+$name) -ErrorAction SilentlyContinue
}
$env:FULLN6_GIT_HEAD=$head
$env:FULLN6_GIT_BRANCH=$branch
$env:FULLN6_GIT_CLEAN='1'
$cudaStdioSmoke=Join-Path $root 'scripts\smoke_phase1b_full_n6_cuda_stdio.jl'
$smokeStdout=Join-Path ([System.IO.Path]::GetTempPath()) ('fulln6-cuda-stdio-'+[guid]::NewGuid().ToString('N')+'.out.log')
$smokeStderr=Join-Path ([System.IO.Path]::GetTempPath()) ('fulln6-cuda-stdio-'+[guid]::NewGuid().ToString('N')+'.err.log')
$smokeArguments=@('-g0','--startup-file=no','--history-file=no',"`"--project=$root`"","`"$cudaStdioSmoke`"")
$smokeProcess=Start-Process -FilePath $julia -ArgumentList $smokeArguments -RedirectStandardOutput $smokeStdout -RedirectStandardError $smokeStderr -PassThru -Wait -WindowStyle Hidden
$smokeOutput=Get-Content -Raw -LiteralPath $smokeStdout
if($smokeProcess.ExitCode -ne 0 -or $smokeOutput -notmatch 'FULLN6_CUDA_STDIO_SMOKE_PASS') {
  throw "Full-N=6 CUDA stdio smoke failed; stdout=$smokeStdout stderr=$smokeStderr"
}
Remove-Item -LiteralPath $smokeStdout,$smokeStderr

$resultsParent=Join-Path $root 'results\phase1b-full-n6-repeats'
New-Item -ItemType Directory -Force -Path $resultsParent | Out-Null
$runLeaf=(Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssfffZ')+'-'+[guid]::NewGuid().ToString('N').Substring(0,8)
$out=Join-Path $resultsParent $runLeaf
New-Item -ItemType Directory -Path $out | Out-Null
$resultsParentResolved=(Resolve-Path -LiteralPath $resultsParent).Path
Assert-NotReparsePoint $resultsParentResolved
$out=Assert-DirectDirectory $out $resultsParentResolved $runLeaf

$env:FULLN6_RUN_ROOT=$out
$env:FULLN6_CONTRACT_SHA256=$contractHash
$env:FULLN6_PHASE1_O5_CONTRACT_SHA256=$phase1ContractHash
$env:FULLN6_ORIGINAL_WORKSPACE=$originalRoot
$env:FULLN6_EFFECTIVE_WORKSPACE=$root

$sourceProbe=Join-Path $root 'scripts\write_phase1b_full_n6_source_manifest.jl'
$runtimeSourceManifest=Join-Path ([System.IO.Path]::GetTempPath()) ('fulln6-source-'+[guid]::NewGuid().ToString('N')+'.json')
$env:FULLN6_SOURCE_MANIFEST_OUTPUT=$runtimeSourceManifest
& $julia -g0 --startup-file=no --history-file=no "--project=$root" $sourceProbe
if($LASTEXITCODE -ne 0 -or -not (Test-Path -LiteralPath $runtimeSourceManifest -PathType Leaf)) {
  throw 'Full-N=6 runtime source-manifest probe failed.'
}
$runtimeSources=Read-JsonUtf8NoBom $runtimeSourceManifest
$sourceEntries=@($runtimeSources.PSObject.Properties | Sort-Object Name | ForEach-Object {
  $sourcePath=(Resolve-Path -LiteralPath $_.Value.path).Path
  $sourceHash=[string]$_.Value.sha256
  if((Get-Sha256 $sourcePath) -cne $sourceHash) {throw "Runtime source hash mismatch: $sourcePath"}
  [ordered]@{label=('runtime:'+([string]$_.Name));path=$sourcePath;sha256=$sourceHash}
})
Remove-Item -LiteralPath $runtimeSourceManifest
$launcherSources=@(
  'scripts\write_phase1b_full_n6_source_manifest.jl',
  'scripts\smoke_phase1b_full_n6_cuda_stdio.jl',
  'scripts\validate_o5_phase1b_full_n6_child.jl',
  'scripts\validate_o5_phase1b_full_n6_sector_aggregate.jl',
  'scripts\validate_o5_phase1b_full_n6_top_aggregate.jl',
  'scripts\run_phase1b_full_n6_repeats.ps1',
  'schemas\phase1b_full_n6_repeat_child.schema.json',
  'schemas\phase1b_full_n6_repeat_child_receipt.schema.json',
  'schemas\phase1b_full_n6_repeat_sector_aggregate.schema.json',
  'schemas\phase1b_full_n6_repeat_aggregate.schema.json',
  'schemas\phase1b_full_n6_repeat_receipt.schema.json'
)
$sourceEntries += @($launcherSources | ForEach-Object {
  $absolute=(Resolve-Path -LiteralPath (Join-Path $root $_)).Path
  [ordered]@{label=('launcher:'+$_);path=$absolute;sha256=(Get-Sha256 $absolute)}
})
$sourceLabels=@($sourceEntries | ForEach-Object {$_.label})
if(@($sourceLabels | Sort-Object -Unique).Count -ne $sourceLabels.Count) {throw 'Source-manifest labels are not unique.'}
$expectedRuntimeLabels=@(
  'runtime:adapter',
  'runtime:phase1_common',
  'runtime:phase0_common',
  'runtime:safe_fuzzified_cpu',
  'runtime:phase1_contract',
  'runtime:phase1b_contract',
  'runtime:project',
  'runtime:manifest',
  'runtime:local_preferences',
  'runtime:fuzzified_cuda_extension',
  'runtime:cuda_compilation',
  'runtime:krylovkit_algorithms_defaults',
  'runtime:krylovkit_eigsolve_dispatch',
  'runtime:krylovkit_block_eigensolver',
  'runtime:krylovkit_block_factorization',
  'runtime:full_n6_adapter',
  'runtime:phase1b_full_n6_contract'
)
$expectedSourceLabels=@($expectedRuntimeLabels)+@($launcherSources | ForEach-Object {'launcher:'+$_})
if((@($sourceLabels | Sort-Object) -join '|') -cne (@($expectedSourceLabels | Sort-Object) -join '|')) {
  throw 'Source-manifest label set does not exactly match the frozen launcher set.'
}
$sourceManifest=[ordered]@{schema_version=$SourceManifestSchema;entries=$sourceEntries}
$sourceManifestPath=Join-Path $out 'launcher_source_manifest.json'
Write-JsonUtf8NoBom $sourceManifestPath $sourceManifest 20
Assert-DirectFile $sourceManifestPath $out 'launcher_source_manifest.json' | Out-Null
$sourceManifestHash=Get-Sha256 $sourceManifestPath
$env:FULLN6_SOURCE_MANIFEST_PATH=$sourceManifestPath
$env:FULLN6_SOURCE_MANIFEST_SHA256=$sourceManifestHash

function Assert-FullN6SourceState {
  $currentHead=Get-GitScalar -WorkTree $root -GitArguments @('rev-parse','HEAD')
  $currentBranch=Get-GitScalar -WorkTree $root -GitArguments @('branch','--show-current')
  $currentOriginalHead=Get-GitScalar -WorkTree $originalRoot -GitArguments @('rev-parse','HEAD')
  if($currentHead -cne $head -or $currentBranch -cne $branch -or $currentOriginalHead -cne $head) {
    throw 'Full-N=6 source HEAD or branch changed.'
  }
  $currentDirty=@(Invoke-GitLines -WorkTree $root -GitArguments @('status','--short'))
  $currentOriginalDirty=@(Invoke-GitLines -WorkTree $originalRoot -GitArguments @('status','--short'))
  if($currentDirty.Count -ne 0 -or $currentOriginalDirty.Count -ne 0) {
    throw 'Full-N=6 source tree became dirty.'
  }
  if((Get-Sha256 $contract) -cne $contractHash) {throw 'Full-N=6 contract hash changed.'}
  if((Get-Sha256 $phase1Contract) -cne $phase1ContractHash) {throw 'Phase 1 O(5) contract hash changed.'}
  foreach($entry in $sourceEntries) {
    if(-not (Test-Path -LiteralPath $entry.path -PathType Leaf)) {throw "Full-N=6 source disappeared: $($entry.path)"}
    if((Get-Sha256 $entry.path) -cne $entry.sha256) {throw "Full-N=6 source hash changed: $($entry.path)"}
  }
  if((Get-Sha256 $sourceManifestPath) -cne $sourceManifestHash) {throw 'Launcher source-manifest hash changed.'}
}

$childScript=Join-Path $root 'scripts\validate_o5_phase1b_full_n6_child.jl'
$sectorAggregateScript=Join-Path $root 'scripts\validate_o5_phase1b_full_n6_sector_aggregate.jl'
$topAggregateScript=Join-Path $root 'scripts\validate_o5_phase1b_full_n6_top_aggregate.jl'
$children=@()
$childReceiptBindings=@()
$sectorAggregateBindings=@()
$sectorAggregatePaths=@()
$allChildrenPass=$true
$allSectorAggregatesPass=$true

foreach($sector in $Sectors) {
  Assert-FullN6SourceState
  $sectorDir=Join-Path $out $sector
  New-Item -ItemType Directory -Path $sectorDir | Out-Null
  $sectorDir=Assert-DirectDirectory $sectorDir $out $sector
  $sectorChildReceipts=@()
  $sectorChildrenPass=$true

  foreach($mode in $Modes) {
    foreach($repeat in 1..3) {
      Assert-FullN6SourceState
      $childLeaf="$mode-$repeat"
      $childDir=Join-Path $sectorDir $childLeaf
      New-Item -ItemType Directory -Path $childDir | Out-Null
      $childDir=Assert-DirectDirectory $childDir $sectorDir $childLeaf
      $prelaunch=Get-GpuSample 0
      if($null -eq $prelaunch) {throw 'nvidia-smi prelaunch sample unavailable.'}
      if($prelaunch.device_name -cne 'NVIDIA GeForce RTX 4070') {throw "Unexpected GPU: $($prelaunch.device_name)"}

      $invocation=[guid]::NewGuid().ToString('D').ToLowerInvariant()
      $startedUtc=(Get-Date).ToUniversalTime().ToString('o')
      $env:FULLN6_SECTOR=$sector
      $env:FULLN6_MODE=$mode
      $env:FULLN6_REPEAT_INDEX=[string]$repeat
      $env:FULLN6_INVOCATION_UUID=$invocation
      $env:FULLN6_STARTED_UTC=$startedUtc
      $env:FULLN6_OUTPUT=$childDir
      $env:FULLN6_EXTERNAL_USED_BYTES=[string][int64]([double]$prelaunch.used_mib*1MB)

      $stdout=Join-Path $childDir 'stdout.log'
      $stderr=Join-Path $childDir 'stderr.log'
      $arguments=@('-g0','--startup-file=no','--history-file=no',"`"--project=$root`"","`"$childScript`"")
      $process=Start-Process -FilePath $julia -ArgumentList $arguments -RedirectStandardOutput $stdout -RedirectStandardError $stderr -PassThru -WindowStyle Hidden
      $processHandle=$process.Handle
      $process.Refresh()
      $baseline=Get-GpuSample $process.Id
      if($null -eq $baseline) {throw 'nvidia-smi child baseline unavailable.'}
      $samples=@($baseline)
      while(-not $process.HasExited) {
        $sample=Get-GpuSample $process.Id
        if($null -ne $sample) {$samples += $sample}
        Start-Sleep -Milliseconds 200
        $process.Refresh()
      }
      $process.WaitForExit()
      $process.Refresh()
      $exitCodeValue=$process.ExitCode
      if($null -eq $exitCodeValue) {throw 'Child exit code unavailable.'}
      $exitCode=[int]$exitCodeValue
      $launcherEndedUtc=(Get-Date).ToUniversalTime().ToString('o')
      $finish=Get-GpuSample $process.Id
      if($null -ne $finish) {$samples += $finish}
      Assert-DirectFile $stdout $childDir 'stdout.log' | Out-Null
      Assert-DirectFile $stderr $childDir 'stderr.log' | Out-Null

      $peakSamples=@($prelaunch)+@($samples)
      $peak=($peakSamples | Measure-Object used_mib -Maximum).Maximum
      $uuidMismatchCount=@($samples | Where-Object {$_.device_uuid -cne $baseline.device_uuid -or $_.pid -ne $process.Id}).Count
      $targetPidSamples=@($samples | Where-Object {$_.target_pid_present}).Count
      $telemetryPass=(
        $samples.Count -ge 2 -and
        $targetPidSamples -ge 1 -and
        $uuidMismatchCount -eq 0 -and
        $prelaunch.device_uuid -ceq $baseline.device_uuid -and
        $prelaunch.device_name -ceq $baseline.device_name -and
        $baseline.device_name -ceq 'NVIDIA GeForce RTX 4070' -and
        [double]$peak -le $GpuMemoryLimitMiB
      )
      $telemetry=[ordered]@{
        schema_version=$TelemetrySchema
        prelaunch_baseline=$prelaunch
        baseline=$baseline
        samples=$samples
        sample_count=$samples.Count
        target_pid_sample_count=$targetPidSamples
        peak_total_used_mib=[double]$peak
        limit_mib=$GpuMemoryLimitMiB
        pass=[bool]$telemetryPass
      }
      $telemetryPath=Join-Path $childDir 'external_gpu_telemetry.json'
      Write-JsonUtf8NoBom $telemetryPath $telemetry 30
      Assert-DirectFile $telemetryPath $childDir 'external_gpu_telemetry.json' | Out-Null

      $componentPath=Join-Path $childDir 'phase1b_full_n6_repeat_child.json'
      $componentStatus='missing'
      $componentSchema='missing'
      $componentValid=$false
      $evidence=[ordered]@{}
      $processIdentity=[ordered]@{
        pid=$process.Id
        started_utc=$startedUtc
        ended_utc=$launcherEndedUtc
        invocation_uuid=$invocation
        cuda_uuid=$baseline.device_uuid
      }
      if(Test-Path -LiteralPath $componentPath -PathType Leaf) {
        try {
          Assert-DirectFile $componentPath $childDir 'phase1b_full_n6_repeat_child.json' | Out-Null
          Assert-JsonSchema $componentPath $childSchemaPath
          $component=Read-JsonUtf8NoBom $componentPath
          $componentStatus=[string]$component.status
          $componentSchema=[string]$component.schema_version
          if($componentStatus -ceq 'computed_unvalidated' -and $componentSchema -ceq $ComponentSchema) {
            $repeatIdentity=$component.repeat_identity
            $environmentIdentity=$component.environment.process_identity
            $componentEndedUtc=[string]$repeatIdentity.ended_utc
            $processIdentity=[ordered]@{
              pid=$process.Id
              started_utc=$startedUtc
              ended_utc=$componentEndedUtc
              invocation_uuid=$invocation
              cuda_uuid=$baseline.device_uuid
            }
            $componentValid=(
              [string]$component.sector -ceq $sector -and
              [string]$component.mode -ceq $mode -and
              [int]$component.repeat_index -eq $repeat -and
              [string]$component.backend_id -ceq $BackendId -and
              [string]$component.namespace -ceq $Namespace -and
              [string]$repeatIdentity.sector -ceq $sector -and
              [string]$repeatIdentity.mode -ceq $mode -and
              [int]$repeatIdentity.repeat_index -eq $repeat -and
              [string]$repeatIdentity.backend_id -ceq $BackendId -and
              [string]$repeatIdentity.namespace -ceq $Namespace -and
              [string]$repeatIdentity.contract_sha256 -ceq $contractHash -and
              [string]$repeatIdentity.phase1_o5_contract_sha256 -ceq $phase1ContractHash -and
              (Test-ProcessIdentity $repeatIdentity $processIdentity $false) -and
              (Test-ProcessIdentity $environmentIdentity $processIdentity $true)
            )
            foreach($name in $EvidenceLeaves.Keys) {
              $expectedLeaf=$EvidenceLeaves[$name]
              $claim=$component.published_evidence.$name
              if($null -eq $claim -or [string]$claim.path -cne $expectedLeaf) {
                $componentValid=$false
                continue
              }
              $evidencePath=Join-Path $childDir $expectedLeaf
              if(-not (Test-Path -LiteralPath $evidencePath -PathType Leaf)) {
                $componentValid=$false
                continue
              }
              Assert-DirectFile $evidencePath $childDir $expectedLeaf | Out-Null
              $actualHash=Get-Sha256 $evidencePath
              $evidence[$name]=$actualHash
              if($actualHash -cne [string]$claim.file_sha256) {$componentValid=$false}
            }
            if($evidence.Count -ne $EvidenceLeaves.Count) {$componentValid=$false}
          } elseif($componentStatus -cne 'failed' -or $componentSchema -cne $ComponentSchema) {
            throw 'Component status/schema is not recognized.'
          }
        } catch {
          $componentStatus='unreadable'
          $componentSchema='unreadable'
          $componentValid=$false
          $evidence=[ordered]@{}
        }
      }

      $childPass=(
        $exitCode -eq 0 -and
        $telemetryPass -and
        $componentStatus -ceq 'computed_unvalidated' -and
        $componentSchema -ceq $ComponentSchema -and
        $componentValid
      )
      if($componentStatus -ceq 'computed_unvalidated' -and -not $componentValid) {
        $componentStatus='unreadable'
        $componentSchema='unreadable'
      }
      if($componentStatus -cne 'computed_unvalidated') {
        foreach($name in $EvidenceLeaves.Keys) {
          $evidencePath=Join-Path $childDir $EvidenceLeaves[$name]
          if(Test-Path -LiteralPath $evidencePath -PathType Leaf) {
            Assert-DirectFile $evidencePath $childDir $EvidenceLeaves[$name] | Out-Null
            Remove-Item -LiteralPath $evidencePath
          }
        }
        $evidence=[ordered]@{}
      }
      $childReceipt=[ordered]@{
        schema_version=$ChildReceiptSchema
        status=if($childPass){'computed_unvalidated'}else{'failed'}
        sector=$sector
        mode=$mode
        repeat_index=$repeat
        invocation_uuid=$invocation
        exit_code=$exitCode
        component_relative_path='phase1b_full_n6_repeat_child.json'
        component_sha256=if(Test-Path -LiteralPath $componentPath -PathType Leaf){Get-Sha256 $componentPath}else{''}
        component_schema=$componentSchema
        component_status=$componentStatus
        evidence_sha256=$evidence
        telemetry_relative_path='external_gpu_telemetry.json'
        telemetry_sha256=Get-Sha256 $telemetryPath
        telemetry=$telemetry
        contract_sha256=$contractHash
        phase1_o5_contract_sha256=$phase1ContractHash
        original_workspace_path=$originalRoot
        effective_launch_workspace_path=$root
        stdout_sha256=Get-Sha256 $stdout
        stderr_sha256=Get-Sha256 $stderr
        process_identity=$processIdentity
      }
      $childReceiptPath=Join-Path $childDir 'child_receipt.json'
      Write-JsonUtf8NoBom $childReceiptPath $childReceipt 40
      Assert-DirectFile $childReceiptPath $childDir 'child_receipt.json' | Out-Null
      Assert-JsonSchema $childReceiptPath $childReceiptSchemaPath
      $sectorChildReceipts += $childReceiptPath
      $children += $childReceipt
      $childReceiptBindings += [ordered]@{
        sector=$sector
        mode=$mode
        repeat_index=$repeat
        relative_path="$sector/$childLeaf/child_receipt.json"
        sha256=Get-Sha256 $childReceiptPath
      }
      if(-not $childPass) {$sectorChildrenPass=$false;$allChildrenPass=$false}
    }
  }

  Assert-FullN6SourceState
  $sectorAggregatePath=Join-Path $sectorDir 'phase1b_full_n6_repeat_sector_aggregate.json'
  $sectorStdout=Join-Path $sectorDir 'sector_aggregate_stdout.log'
  $sectorStderr=Join-Path $sectorDir 'sector_aggregate_stderr.log'
  $sectorAggregateExit=1
  if($sectorChildrenPass) {
    $env:FULLN6_SECTOR=$sector
    $env:FULLN6_CHILD_RECEIPTS=($sectorChildReceipts -join ';')
    $env:FULLN6_OUTPUT=$sectorDir
    $aggregateArguments=@('-g0','--startup-file=no','--history-file=no',"`"--project=$root`"","`"$sectorAggregateScript`"")
    $aggregateProcess=Start-Process -FilePath $julia -ArgumentList $aggregateArguments -RedirectStandardOutput $sectorStdout -RedirectStandardError $sectorStderr -PassThru -Wait -WindowStyle Hidden
    $sectorAggregateExit=[int]$aggregateProcess.ExitCode
  } else {
    Write-JsonUtf8NoBom $sectorStdout '' 2
    Write-JsonUtf8NoBom $sectorStderr 'Sector aggregate skipped because at least one child failed.' 2
  }
  Assert-DirectFile $sectorStdout $sectorDir 'sector_aggregate_stdout.log' | Out-Null
  Assert-DirectFile $sectorStderr $sectorDir 'sector_aggregate_stderr.log' | Out-Null
  $sectorAggregateStatus='missing'
  $sectorAggregateVersion='missing'
  $sectorAggregateHash=''
  if(Test-Path -LiteralPath $sectorAggregatePath -PathType Leaf) {
    Assert-DirectFile $sectorAggregatePath $sectorDir 'phase1b_full_n6_repeat_sector_aggregate.json' | Out-Null
    try {
      $sectorAggregateObject=Read-JsonUtf8NoBom $sectorAggregatePath
      Assert-JsonSchema $sectorAggregatePath $sectorAggregateSchemaPath
      $sectorAggregateStatus=[string]$sectorAggregateObject.status
      $sectorAggregateVersion=[string]$sectorAggregateObject.schema_version
      $sectorAggregateHash=Get-Sha256 $sectorAggregatePath
    } catch {
      $sectorAggregateStatus='unreadable'
      $sectorAggregateVersion='unreadable'
    }
  }
  $sectorAggregatePass=(
    $sectorAggregateExit -eq 0 -and
    $sectorAggregateStatus -ceq 'computed_unvalidated' -and
    $sectorAggregateVersion -ceq $SectorAggregateSchema
  )
  if(-not $sectorAggregatePass) {$allSectorAggregatesPass=$false}
  $sectorAggregateBindings += [ordered]@{
    sector=$sector
    relative_path="$sector/phase1b_full_n6_repeat_sector_aggregate.json"
    sha256=$sectorAggregateHash
    exit_code=$sectorAggregateExit
    status=$sectorAggregateStatus
    schema_version=$sectorAggregateVersion
    stdout_relative_path="$sector/sector_aggregate_stdout.log"
    stdout_sha256=Get-Sha256 $sectorStdout
    stderr_relative_path="$sector/sector_aggregate_stderr.log"
    stderr_sha256=Get-Sha256 $sectorStderr
  }
  if($sectorAggregatePass) {$sectorAggregatePaths += $sectorAggregatePath}
}

$invocations=@($children | ForEach-Object {$_.process_identity.invocation_uuid})
$processStartIdentities=@($children | ForEach-Object {
  "$($_.process_identity.invocation_uuid)|$($_.process_identity.pid)|$($_.process_identity.started_utc)"
})
$cudaUuids=@($children | ForEach-Object {Normalize-GpuUuid ([string]$_.process_identity.cuda_uuid)} | Sort-Object -Unique)
if($children.Count -ne 42 -or
   @($invocations | Sort-Object -Unique).Count -ne 42 -or
   @($processStartIdentities | Sort-Object -Unique).Count -ne 42 -or
   $cudaUuids.Count -ne 1) {
  $allChildrenPass=$false
}

Assert-FullN6SourceState
$topAggregatePath=Join-Path $out 'phase1b_full_n6_repeat_aggregate.json'
$topStdout=Join-Path $out 'aggregate_stdout.log'
$topStderr=Join-Path $out 'aggregate_stderr.log'
$topAggregateExit=1
if($allChildrenPass -and $allSectorAggregatesPass -and $sectorAggregatePaths.Count -eq 7) {
  $env:FULLN6_SECTOR_AGGREGATES=($sectorAggregatePaths -join ';')
  $env:FULLN6_OUTPUT=$out
  $topArguments=@('-g0','--startup-file=no','--history-file=no',"`"--project=$root`"","`"$topAggregateScript`"")
  $topProcess=Start-Process -FilePath $julia -ArgumentList $topArguments -RedirectStandardOutput $topStdout -RedirectStandardError $topStderr -PassThru -Wait -WindowStyle Hidden
  $topAggregateExit=[int]$topProcess.ExitCode
} else {
  Write-JsonUtf8NoBom $topStdout '' 2
  Write-JsonUtf8NoBom $topStderr 'Top aggregate skipped because child or sector aggregate evidence failed.' 2
}
Assert-DirectFile $topStdout $out 'aggregate_stdout.log' | Out-Null
Assert-DirectFile $topStderr $out 'aggregate_stderr.log' | Out-Null
Assert-FullN6SourceState
$topAggregateStatus='missing'
$topAggregateVersion='missing'
$topAggregateHash=''
if(Test-Path -LiteralPath $topAggregatePath -PathType Leaf) {
  Assert-DirectFile $topAggregatePath $out 'phase1b_full_n6_repeat_aggregate.json' | Out-Null
  try {
    $topAggregateObject=Read-JsonUtf8NoBom $topAggregatePath
    Assert-JsonSchema $topAggregatePath $topAggregateSchemaPath
    $topAggregateStatus=[string]$topAggregateObject.status
    $topAggregateVersion=[string]$topAggregateObject.schema_version
    $topAggregateHash=Get-Sha256 $topAggregatePath
  } catch {
    $topAggregateStatus='unreadable'
    $topAggregateVersion='unreadable'
  }
}
$topAggregatePass=(
  $topAggregateExit -eq 0 -and
  $topAggregateStatus -ceq 'computed_unvalidated' -and
  $topAggregateVersion -ceq $TopAggregateSchema
)
$aggregateBinding=[ordered]@{
  relative_path='phase1b_full_n6_repeat_aggregate.json'
  sha256=$topAggregateHash
  exit_code=$topAggregateExit
  status=$topAggregateStatus
  schema_version=$topAggregateVersion
  stdout_relative_path='aggregate_stdout.log'
  stdout_sha256=Get-Sha256 $topStdout
  stderr_relative_path='aggregate_stderr.log'
  stderr_sha256=Get-Sha256 $topStderr
}

Assert-FullN6SourceState
$finalStatus=if($allChildrenPass -and $allSectorAggregatesPass -and $topAggregatePass){'computed_unvalidated'}else{'failed'}
$finalReceipt=[ordered]@{
  schema_version=$FinalReceiptSchema
  status=$finalStatus
  diagnostic_dirty=$false
  backend_id=$BackendId
  namespace=$Namespace
  contract_sha256=$contractHash
  phase1_o5_contract_sha256=$phase1ContractHash
  git_head=$head
  git_branch=$branch
  git_status=@()
  original_workspace_path=$originalRoot
  effective_launch_workspace_path=$root
  source_manifest_relative_path='launcher_source_manifest.json'
  source_manifest_sha256=$sourceManifestHash
  source_manifest=$sourceManifest
  children=$children
  child_receipt_bindings=$childReceiptBindings
  sector_aggregate_bindings=$sectorAggregateBindings
  aggregate_binding=$aggregateBinding
}
$finalReceiptPath=Join-Path $out 'phase1b_full_n6_repeat_receipt.json'
Write-JsonUtf8NoBom $finalReceiptPath $finalReceipt 50
Assert-DirectFile $finalReceiptPath $out 'phase1b_full_n6_repeat_receipt.json' | Out-Null
Assert-JsonSchema $finalReceiptPath $finalReceiptSchemaPath
$env:FULLN6_FINAL_RECEIPT_VALIDATE=$finalReceiptPath
& $julia -g0 --startup-file=no --history-file=no "--project=$root" $sourceProbe
if($LASTEXITCODE -ne 0) {throw 'Full-N=6 final receipt validation failed.'}
if($finalStatus -cne 'computed_unvalidated') {exit 1}
