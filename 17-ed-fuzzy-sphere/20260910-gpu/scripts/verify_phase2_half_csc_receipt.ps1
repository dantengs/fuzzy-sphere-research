[CmdletBinding()]
param([Parameter(Mandatory=$true)][string]$ReceiptPath,[Parameter(Mandatory=$true)][string]$JuliaExe)
$ErrorActionPreference='Stop';Set-StrictMode -Version Latest
$root=(Resolve-Path (Join-Path $PSScriptRoot '..')).Path;$wrapper=(Resolve-Path -LiteralPath $ReceiptPath).Path;$runRoot=Split-Path -Parent $wrapper
$env:JULIA_DEPOT_PATH=Join-Path $root '.julia-depot';$env:JULIA_LOAD_PATH='@;@stdlib';$env:JULIA_NUM_THREADS='1'
if((Split-Path -Leaf $wrapper) -cne 'phase2_formal_evidence.json'){throw 'ReceiptPath must be phase2_formal_evidence.json.'}
foreach($path in @($wrapper,(Join-Path $runRoot 'phase2_receipt.json'),(Join-Path $runRoot 'phase2_component.json'),(Join-Path $runRoot 'stdout.log'),(Join-Path $runRoot 'stderr.log'),(Join-Path $runRoot 'external_gpu_telemetry.json'),(Join-Path $runRoot 'source_manifest.json'))){$item=Get-Item -Force -LiteralPath $path;if(($item.Attributes -band [IO.FileAttributes]::ReparsePoint) -ne 0){throw "reparse-point evidence is prohibited: $path"}}
$wrapperJson=[IO.File]::ReadAllText($wrapper,(New-Object Text.UTF8Encoding($false,$true)));$receiptJson=[IO.File]::ReadAllText((Join-Path $runRoot 'phase2_receipt.json'),(New-Object Text.UTF8Encoding($false,$true)))
if(-not ($wrapperJson | Test-Json -SchemaFile (Join-Path $root 'schemas\phase2_half_csc_formal_evidence.schema.json') -ErrorAction Stop)){throw 'formal wrapper schema validation failed.'}
if(-not ($receiptJson | Test-Json -SchemaFile (Join-Path $root 'schemas\phase2_half_csc_poc_receipt.schema.json') -ErrorAction Stop)){throw 'P2 receipt schema validation failed.'}
& $JuliaExe -g0 --startup-file=no --history-file=no "--project=$root" (Join-Path $root 'scripts\verify_phase2_half_csc_formal_evidence.jl') $runRoot
if($LASTEXITCODE -ne 0){throw 'P2 formal semantic verification failed.'}
