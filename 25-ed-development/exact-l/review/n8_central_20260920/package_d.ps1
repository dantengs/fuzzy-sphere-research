$ErrorActionPreference = 'Stop'
$root = (Resolve-Path -LiteralPath "$PSScriptRoot/candidate_d").Path
$base = (Resolve-Path -LiteralPath "$PSScriptRoot/candidate_c").Path
$roots = @('Project.toml','Manifest.toml','test','models','packages','experiments','scripts','cluster','cluster_n8')
$paths = [System.Collections.Generic.List[string]]::new()
foreach ($sourceRoot in $roots) {
  $item = Get-Item -LiteralPath (Join-Path $root $sourceRoot)
  if ($item.PSIsContainer) { $items = Get-ChildItem -LiteralPath $item.FullName -Recurse -File } else { $items = @($item) }
  foreach ($file in $items) { $paths.Add([IO.Path]::GetRelativePath($root,$file.FullName).Replace('\','/')) }
}
$paths.Sort([StringComparer]::Ordinal)
$changed = @()
$lines = foreach ($path in $paths) {
  $hash = (Get-FileHash -LiteralPath (Join-Path $root $path) -Algorithm SHA256).Hash.ToLowerInvariant()
  $baseline = Join-Path $base $path
  if (!(Test-Path -LiteralPath $baseline) -or (Get-FileHash -LiteralPath $baseline -Algorithm SHA256).Hash.ToLowerInvariant() -ne $hash) { $changed += $path }
  "$hash  $path"
}
$expected = @('experiments/n8_l2_witness.jl','test/test_n8_l2_witness.jl','experiments/n8_legacy_regression.jl','test/test_n8_l2_runner_binding.jl','experiments/legacy_n8_q11_export.jl','experiments/legacy_q11_joint_refinement.jl','test/test_legacy_q11_joint_refinement.jl','experiments/n8_q11_global_regression.jl','test/test_n8_acceptance_match.jl','test/test_n8_q11_eight_sector_contract.jl','test/runtests.jl')
if (@(Compare-Object $expected $changed).Count -ne 0) { throw "Unexpected C changes: $changed" }
$utf8 = [Text.UTF8Encoding]::new($false)
[IO.File]::WriteAllText((Join-Path $root 'deployment_sources.sha256'), ($lines -join "`n") + "`n", $utf8)
$manifest = (Get-FileHash -LiteralPath (Join-Path $root 'deployment_sources.sha256')).Hash.ToLowerInvariant()
$identity = "deployment_id = `"n8-gemini-gpt-20260920-central-d`"`nbase_commit = `"286e2ac906b51473782d7495175ee61068c9872f`"`nsource_manifest_sha256 = `"$manifest`"`n"
[IO.File]::WriteAllText((Join-Path $root 'deployment_identity.toml'), $identity, $utf8)
& tar -czf "$PSScriptRoot/candidate_d.tar.gz" -C $root .
if ($LASTEXITCODE -ne 0) { throw 'tar failed' }
[PSCustomObject]@{manifest_sha256=$manifest;archive_sha256=(Get-FileHash -LiteralPath "$PSScriptRoot/candidate_d.tar.gz").Hash.ToLowerInvariant();source_files=$paths.Count;changes=$changed} | ConvertTo-Json