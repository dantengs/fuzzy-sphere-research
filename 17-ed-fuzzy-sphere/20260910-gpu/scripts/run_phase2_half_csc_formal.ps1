[CmdletBinding()]
param(
  [Parameter(Mandatory=$true)][ValidateSet('P2-F0','P2-F1')][string]$Stage,
  [Parameter(Mandatory=$true)][ValidateSet('cpu','upstream_cuda','half_csc_cuda')][string]$Backend,
  [Parameter(Mandatory=$true)][string]$JuliaExe,
  [string]$OutputDirectory
)

# Formal P2 fixture evidence only.  This launcher deliberately has no sector, cache,
# streaming, multi-GPU, or performance mode.
$ErrorActionPreference='Stop'
Set-StrictMode -Version Latest

function Write-JsonUtf8NoBom([string]$Path,$Value,[int]$Depth=40) {
  $json=$Value | ConvertTo-Json -Depth $Depth -Compress
  [System.IO.File]::WriteAllText($Path,$json,(New-Object System.Text.UTF8Encoding($false)))
}
function Read-JsonUtf8NoBom([string]$Path) {
  $bytes=[System.IO.File]::ReadAllBytes($Path)
  if($bytes.Length -ge 3 -and $bytes[0] -eq 0xef -and $bytes[1] -eq 0xbb -and $bytes[2] -eq 0xbf){throw "UTF-8 BOM is prohibited: $Path"}
  $utf8=New-Object System.Text.UTF8Encoding($false,$true)
  return ($utf8.GetString($bytes) | ConvertFrom-Json -AsHashtable -DateKind String)
}
function Get-Sha256([string]$Path){(Get-FileHash -Algorithm SHA256 -LiteralPath $Path).Hash.ToLowerInvariant()}
function Git-Scalar([string]$Root,[string[]]$GitArguments){$x=@(& git -C $Root @GitArguments);if($LASTEXITCODE -ne 0 -or $x.Count -ne 1){throw "git $($GitArguments -join ' ') failed"};([string]$x[0]).Trim()}
function Git-Lines([string]$Root,[string[]]$GitArguments){$x=@(& git -C $Root @GitArguments);if($LASTEXITCODE -ne 0){throw "git $($GitArguments -join ' ') failed"};@($x)}
function Normalize-GpuUuid([string]$Value){$x=$Value.Trim().ToLowerInvariant();if($x.StartsWith('gpu-')){$x=$x.Substring(4)};$x}
function Assert-DirectEvidencePath([string]$Path,[string]$Parent,[string]$Leaf) {
  $resolved=(Resolve-Path -LiteralPath $Path).Path; $item=Get-Item -Force -LiteralPath $resolved
  if((Split-Path -Parent $resolved) -cne $Parent -or (Split-Path -Leaf $resolved) -cne $Leaf){throw "evidence path is not direct: $Path"}
  if(($item.Attributes -band [IO.FileAttributes]::ReparsePoint) -ne 0){throw "reparse-point evidence is prohibited: $Path"}
  $resolved
}
function Get-GpuSample([int]$TargetPid) {
  $sampledUtc=(Get-Date).ToUniversalTime().ToString('yyyy-MM-ddTHH:mm:ss.fffZ')
  $lines=@(& nvidia-smi --query-gpu=uuid,name,memory.total,memory.used,utilization.gpu --format=csv,noheader,nounits 2>$null)
  if($lines.Count -ne 1 -or [string]::IsNullOrWhiteSpace($lines[0])){return $null}
  $f=$lines[0] -split ',\s*';if($f.Count -ne 5){return $null}
  $present=$false
  if($TargetPid -gt 0){foreach($line in @(& nvidia-smi --query-compute-apps=pid,gpu_uuid --format=csv,noheader,nounits 2>$null)){
    $p=$line -split ',\s*';$candidate=0
    if($p.Count -eq 2 -and [int]::TryParse($p[0],[ref]$candidate) -and $candidate -eq $TargetPid -and (Normalize-GpuUuid $p[1]) -ceq (Normalize-GpuUuid $f[0])){$present=$true;break}
  }}
  [ordered]@{timestamp_utc=$sampledUtc;device_uuid=(Normalize-GpuUuid $f[0]);device_name=$f[1].Trim();pid=$TargetPid;target_pid_present=$present;total_mib=[double]$f[2];used_mib=[double]$f[3];utilization_percent=[double]$f[4]}
}

if(($Stage -eq 'P2-F0' -and $Backend -ne 'cpu') -or ($Stage -eq 'P2-F1' -and $Backend -notin @('upstream_cuda','half_csc_cuda'))){throw 'Stage/backend contract mismatch.'}
$root=(Resolve-Path (Join-Path $PSScriptRoot '..')).Path
if(-not (Test-Path -LiteralPath $JuliaExe -PathType Leaf)){throw 'JuliaExe must name the pinned Julia executable.'}
$head=Git-Scalar -Root $root -GitArguments @('rev-parse','HEAD');$branch=Git-Scalar -Root $root -GitArguments @('branch','--show-current');$dirty=@(Git-Lines -Root $root -GitArguments @('status','--porcelain'))
if($dirty.Count -ne 0){throw 'Formal P2 evidence requires a clean Git worktree before launch.'}
$contract=Join-Path $root 'docs\ai\phase2-half-csc-contract.json';$contractHash=Get-Sha256 $contract
$project=Join-Path $root 'Project.toml';$manifest=Join-Path $root 'Manifest.toml'
$runId=(Get-Date).ToUniversalTime().ToString('yyyyMMddTHHmmssfffZ')+'-'+[guid]::NewGuid().ToString('N').Substring(0,8)
if([string]::IsNullOrWhiteSpace($OutputDirectory)){$OutputDirectory=Join-Path $root "results\phase2-half-csc\$runId"}
$out=[IO.Path]::GetFullPath($OutputDirectory);$allowed=[IO.Path]::GetFullPath((Join-Path $root 'results\phase2-half-csc'))
if(-not $out.StartsWith($allowed+[IO.Path]::DirectorySeparatorChar,[StringComparison]::OrdinalIgnoreCase)){throw 'OutputDirectory must be a new direct run beneath results\phase2-half-csc.'}
if(-not [StringComparer]::OrdinalIgnoreCase.Equals((Split-Path -Parent $out),$allowed)){throw 'OutputDirectory must be a direct child of results\phase2-half-csc.'}
if(Test-Path -LiteralPath $out){throw 'Formal evidence output directory must not already exist.'};New-Item -ItemType Directory -Path $out | Out-Null

$sourcePaths=@('docs/ai/phase2-half-csc-contract.json','docs/ai/phase2-half-csc-contract.md','schemas/phase2_half_csc_poc_receipt.schema.json','schemas/phase2_half_csc_formal_evidence.schema.json','scripts/Phase2HalfCSC.jl','scripts/Phase2FormalEvidence.jl','scripts/run_phase2_half_csc_formal.jl','scripts/run_phase2_half_csc_formal.ps1','scripts/verify_phase2_half_csc_receipt.jl','scripts/verify_phase2_half_csc_receipt.ps1','scripts/verify_phase2_half_csc_formal_evidence.jl')
$sourceManifest=[ordered]@{schema_version='phase2-half-csc-source-manifest-v1';entries=@($sourcePaths|ForEach-Object{[ordered]@{relative_path=$_;sha256=(Get-Sha256 (Join-Path $root ($_ -replace '/','\')))}})}
$sourceManifestPath=Join-Path $out 'source_manifest.json';Write-JsonUtf8NoBom $sourceManifestPath $sourceManifest

$stdout=Join-Path $out 'stdout.log';$stderr=Join-Path $out 'stderr.log';$componentPath=Join-Path $out 'phase2_component.json';$ready=Join-Path $out 'cuda.ready';$release=Join-Path $out 'cuda.release';$invocation=[guid]::NewGuid().ToString()
$prelaunch=$null;$externalUuid=''
if($Backend -ne 'cpu'){
  if(-not (Get-Command nvidia-smi -ErrorAction SilentlyContinue)){throw 'nvidia-smi is required for formal CUDA evidence.'}
  $prelaunch=Get-GpuSample 0;if($null -eq $prelaunch){throw 'external nvidia-smi prelaunch sample unavailable.'};$externalUuid=$prelaunch.device_uuid
}
$command=('"{0}" -g0 --startup-file=no --history-file=no --project="{1}" "{2}"' -f $JuliaExe,$root,(Join-Path $root 'scripts\run_phase2_half_csc_formal.jl'))
$psi=New-Object Diagnostics.ProcessStartInfo;$psi.FileName=$JuliaExe;$psi.Arguments=('-g0 --startup-file=no --history-file=no --project="{0}" "{1}"' -f $root,(Join-Path $root 'scripts\run_phase2_half_csc_formal.jl'));$psi.WorkingDirectory=$root;$psi.UseShellExecute=$false;$psi.RedirectStandardOutput=$true;$psi.RedirectStandardError=$true;$psi.CreateNoWindow=$true
$envMap=[ordered]@{JULIA_DEPOT_PATH=(Join-Path $root '.julia-depot');JULIA_LOAD_PATH='@;@stdlib';JULIA_NUM_THREADS='1';CUDA_VISIBLE_DEVICES='0';PHASE2_EVIDENCE_ROOT=$root;PHASE2_EVIDENCE_STAGE=$Stage;PHASE2_EVIDENCE_SELECTOR=$Backend;PHASE2_EVIDENCE_COMPONENT_PATH=$componentPath;PHASE2_EVIDENCE_INVOCATION_UUID=$invocation;PHASE2_EVIDENCE_CONTRACT_SHA256=$contractHash;PHASE2_EVIDENCE_SOURCE_MANIFEST_SHA256=(Get-Sha256 $sourceManifestPath);PHASE2_EVIDENCE_PROJECT_SHA256=(Get-Sha256 $project);PHASE2_EVIDENCE_MANIFEST_SHA256=(Get-Sha256 $manifest);PHASE2_EVIDENCE_GIT_HEAD=$head;PHASE2_EVIDENCE_GIT_BRANCH=$branch;PHASE2_EVIDENCE_COMMAND=$command;PHASE2_EVIDENCE_DEVICE_UUID=$externalUuid;PHASE2_EVIDENCE_READY_PATH=$ready;PHASE2_EVIDENCE_RELEASE_PATH=$release}
foreach($key in $envMap.Keys){$psi.EnvironmentVariables[$key]=[string]$envMap[$key]}
$process=New-Object Diagnostics.Process;$process.StartInfo=$psi
if(-not $process.Start()){throw 'Could not start formal Julia component.'}
$telemetry=$null
try {
  if($Backend -eq 'cpu'){$process.WaitForExit()}
  else {
    $deadline=(Get-Date).ToUniversalTime().AddSeconds(120);while(-not (Test-Path -LiteralPath $ready)){if($process.HasExited){throw 'CUDA component exited before telemetry handshake.'};if((Get-Date).ToUniversalTime() -gt $deadline){throw 'CUDA component did not reach telemetry handshake.'};Start-Sleep -Milliseconds 50}
    $baseline=$null;$baselineDeadline=(Get-Date).ToUniversalTime().AddSeconds(15);while($null -eq $baseline -or -not $baseline.target_pid_present){$baseline=Get-GpuSample $process.Id;if($process.HasExited){throw 'CUDA component exited before PID-bound baseline.'};if((Get-Date).ToUniversalTime() -gt $baselineDeadline){throw 'nvidia-smi could not bind the target PID to the selected GPU.'};Start-Sleep -Milliseconds 50}
    [IO.File]::WriteAllText($release,'release',(New-Object Text.UTF8Encoding($false)));$samples=@($baseline)
    while(-not $process.HasExited){
      $sample=Get-GpuSample $process.Id;if($null -eq $sample){throw 'nvidia-smi telemetry sample unavailable.'}
      $process.Refresh();if($process.HasExited -and -not [bool]$sample['target_pid_present']){break}
      $samples += $sample;Start-Sleep -Milliseconds 50
    }
    $process.WaitForExit();$peak=0.0;$targetCount=0
    foreach($telemetrySample in $samples){
      $used=[double]$telemetrySample['used_mib'];if($used -gt $peak){$peak=$used}
      if([bool]$telemetrySample['target_pid_present']){$targetCount++}
    }
    $telemetry=[ordered]@{schema_version='phase2-external-gpu-telemetry-v1';required=$true;prelaunch_baseline=$prelaunch;baseline=$baseline;samples=$samples;sample_count=$samples.Count;peak_total_used_mib=$peak;limit_mib=7372.8;target_pid_sample_count=$targetCount;pass=($samples.Count -ge 2 -and $targetCount -ge 1 -and $peak -le 7372.8)}
  }
} finally {
  $outText=$process.StandardOutput.ReadToEnd();$errText=$process.StandardError.ReadToEnd();[IO.File]::WriteAllText($stdout,$outText,(New-Object Text.UTF8Encoding($false)));[IO.File]::WriteAllText($stderr,$errText,(New-Object Text.UTF8Encoding($false)))
}
if($Backend -eq 'cpu'){$telemetry=[ordered]@{schema_version='phase2-external-gpu-telemetry-v1';required=$false;samples=@()}}
$telemetryPath=Join-Path $out 'external_gpu_telemetry.json';Write-JsonUtf8NoBom $telemetryPath $telemetry
if($process.ExitCode -ne 0){throw "formal component failed with exit code $($process.ExitCode); see $stderr"};if(-not (Test-Path -LiteralPath $componentPath)){throw 'formal component did not write its artifact.'};if($Backend -ne 'cpu' -and -not $telemetry.pass){throw 'external CUDA telemetry failed.'}
$component=Read-JsonUtf8NoBom $componentPath
$component.process.ended_utc=$process.ExitTime.ToUniversalTime().ToString('yyyy-MM-ddTHH:mm:ss.fffZ')
Write-JsonUtf8NoBom $componentPath $component
foreach($path in @($stdout,$stderr,$telemetryPath,$sourceManifestPath,$componentPath)){Assert-DirectEvidencePath $path $out (Split-Path -Leaf $path)|Out-Null}
$comparisons=[ordered]@{};foreach($key in $component.comparisons.Keys){$c=$component.comparisons[$key];$comparisons[$key]=[ordered]@{reference_backend=$c.reference_backend;candidate_backend=$c.candidate_backend;matvec_relative_error=$c.matvec_relative_error;hermiticity_bilinear_defect=$c.hermiticity_bilinear_defect;repeat_relative_spread=$c.repeat_relative_spread;pass=[bool]$c.pass}}
$memory=if($Backend -eq 'cpu'){[ordered]@{external_peak_total_used_mib=0.0;limit_mib=7372.8;target_pid_sample_count=0;pass=$true}}else{[ordered]@{external_peak_total_used_mib=$telemetry.peak_total_used_mib;limit_mib=7372.8;target_pid_sample_count=$telemetry.target_pid_sample_count;pass=[bool]$telemetry.pass}}
[string[]]$completedStages=if($Stage -eq 'P2-F0'){@('P2-F0')}else{@('P2-F0','P2-F1')}
$receipt=[ordered]@{schema_version='phase2-half-csc-poc-receipt-v1';status='computed_unvalidated';validation_stage=$Stage;backend_selector=$Backend;contract_sha256=$contractHash;backend_id=if($Backend -eq 'cpu'){'julia-sparsearrays-full-csc-cpu-fp64-reference-v1'}elseif($Backend -eq 'upstream_cuda'){'cuda-jl-5.11.3-cusparse-full-csc-fp64-reference-v1'}else{'project-resident-lower-half-csc-cuda-atomic-fp64-v1'};namespace=if($Backend -eq 'cpu'){'phase2/o5-vector-highest-weight-v1/cpu-full-csc-fp64-v1'}elseif($Backend -eq 'upstream_cuda'){'phase2/o5-vector-highest-weight-v1/upstream-full-csc-cuda-fp64-v1'}else{'phase2/o5-vector-highest-weight-v1/resident-lower-half-csc-cuda-atomic-fp64-v1'};precision=[ordered]@{value_type='Float64';input_type='Float64';output_type='Float64';arithmetic='FP64'};index_types=[ordered]@{colptr='UInt64';rowid='UInt32';origin=1};matrix_identities=$component.matrix_identities;environment=$component.environment;provenance=[ordered]@{git_branch=$branch;git_head=$head;git_status=@();source_manifest_sha256=(Get-Sha256 $sourceManifestPath);project_sha256=(Get-Sha256 $project);manifest_sha256=(Get-Sha256 $manifest);test_command=$command;stdout_sha256=(Get-Sha256 $stdout);stderr_sha256=(Get-Sha256 $stderr);artifact_sha256='';process=$component.process};coverage=[ordered]@{completed_stages=$completedStages;fixture_ids=@('diagonal-4','offdiagonal-2','tridiagonal-5','empty-columns-6','zero-3');sector_tags=@();vector_case_count=8;bilinear_case_count=3;repeat_count=3;comparison_count=40;exact_structure_pass=$true};execution_attestation=$component.execution_attestation;timings=$component.timings;memory=$memory;comparisons=$comparisons;failures=@()}
$receiptPath=Join-Path $out 'phase2_receipt.json'
# The wrapper is the content-addressed artifact in the frozen inner receipt.  Write it
# once after all leaves exist, then bind its digest into the receipt and rewrite it.
$wrapperPath=Join-Path $out 'phase2_formal_evidence.json';$receipt.provenance.artifact_sha256=(Get-Sha256 $componentPath);Write-JsonUtf8NoBom $receiptPath $receipt
$wrapper=[ordered]@{schema_version='phase2-half-csc-formal-evidence-v1';status='computed_unvalidated';exit_code=$process.ExitCode;contract_sha256=$contractHash;git_branch=$branch;git_head=$head;git_status=@();command=$command;process=$component.process;receipt_relative_path='phase2_receipt.json';receipt_sha256=(Get-Sha256 $receiptPath);component_relative_path='phase2_component.json';component_sha256=(Get-Sha256 $componentPath);stdout_relative_path='stdout.log';stdout_sha256=(Get-Sha256 $stdout);stderr_relative_path='stderr.log';stderr_sha256=(Get-Sha256 $stderr);telemetry_relative_path='external_gpu_telemetry.json';telemetry_sha256=(Get-Sha256 $telemetryPath);source_manifest_relative_path='source_manifest.json';source_manifest_sha256=(Get-Sha256 $sourceManifestPath)}
Write-JsonUtf8NoBom $wrapperPath $wrapper
& $PSScriptRoot\verify_phase2_half_csc_receipt.ps1 -ReceiptPath $wrapperPath -JuliaExe $JuliaExe
if($LASTEXITCODE -ne 0){throw 'formal evidence verifier failed.'}
Write-Host "P2 formal evidence verified: $wrapperPath"
