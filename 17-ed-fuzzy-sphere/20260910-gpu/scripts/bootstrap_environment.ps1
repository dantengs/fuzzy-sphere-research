[CmdletBinding()]
param()

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$julia = 'C:\Users\researcher\Documents\ChatGPT\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe'
$depot = Join-Path $root '.julia-depot'
$registrySource = 'C:\Users\researcher\Documents\ChatGPT\fuzzy sphere技术学习\.julia-depot\registries'
if (-not (Test-Path -LiteralPath $julia)) { throw "Confirmed Julia runtime not found: $julia" }
if (-not (Test-Path -LiteralPath (Join-Path $registrySource 'General.tar.gz'))) { throw "Audited General registry snapshot not found: $registrySource" }

$env:JULIA_DEPOT_PATH = $depot
$env:JULIA_LOAD_PATH = '@;@stdlib'
$env:JULIA_PKG_PRECOMPILE_AUTO = '0'
$hasManifest = Test-Path -LiteralPath (Join-Path $root 'Manifest.toml')
if ($hasManifest) { $env:JULIA_PKG_OFFLINE = 'true' }
New-Item -ItemType Directory -Force -Path $depot | Out-Null
$registryTarget = Join-Path $depot 'registries'
$registrySnapshotTarget = Join-Path $depot 'registry-snapshots'
New-Item -ItemType Directory -Force -Path $registryTarget | Out-Null
New-Item -ItemType Directory -Force -Path $registrySnapshotTarget | Out-Null
foreach ($name in 'General.tar.gz','General.toml') {
    $source = Join-Path $registrySource $name
    $target = Join-Path $registrySnapshotTarget $name
    if (-not (Test-Path -LiteralPath $target)) { Copy-Item -LiteralPath $source -Destination $target }
}
$unpackedRegistry = Join-Path $registryTarget 'General'
if (-not (Test-Path -LiteralPath (Join-Path $unpackedRegistry 'Registry.toml'))) {
    New-Item -ItemType Directory -Force -Path $unpackedRegistry | Out-Null
    & tar.exe -xf (Join-Path $registrySnapshotTarget 'General.tar.gz') -C $unpackedRegistry
    if ($LASTEXITCODE -ne 0) { throw 'Failed to unpack the audited General registry snapshot.' }
}

$pkgCommand = if ($hasManifest) {
    'using Pkg; Pkg.instantiate(); Pkg.precompile()'
} else {
    'using Pkg; Pkg.resolve(); Pkg.instantiate(); Pkg.precompile()'
}
& $julia --startup-file=no --history-file=no "--project=$root" -e $pkgCommand
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

if (-not (Test-Path -LiteralPath (Join-Path $root 'Manifest.toml'))) {
    throw 'Pkg completed without creating Manifest.toml; refusing an unpinned run.'
}
Write-Host "Isolated Julia environment ready: $root"
Write-Host "Local depot: $depot"
