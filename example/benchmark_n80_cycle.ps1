$ErrorActionPreference = 'Stop'
$repoRoot = Split-Path -Parent $PSScriptRoot
$runId = (Get-Date -Format 'yyyyMMdd_HHmmss') + '_' + [guid]::NewGuid().ToString('N').Substring(0,8)
$outDir = Join-Path $repoRoot "output/benchmark_n80_cycle/$runId"
$null = New-Item -ItemType Directory -Path $outDir
$juliaExe = 'D:\Julia-1.11.2\bin\julia.exe'
$runner = Join-Path $PSScriptRoot 'benchmark_n80_cycle.jl'
$sourceFiles = @((Get-ChildItem -LiteralPath (Join-Path $repoRoot 'src') -Filter '*.jl' -Recurse).FullName)
$sourceFiles += @('Project.toml', 'Manifest.toml', 'example/check_mechanical_boundary_branches.jl', 'example/benchmark_n80_cycle.jl', 'example/benchmark_n80_cycle.ps1') | ForEach-Object { Join-Path $repoRoot $_ }
function Get-Identity {
    @($sourceFiles | Sort-Object | ForEach-Object {
        [pscustomobject]@{path=[System.IO.Path]::GetRelativePath($repoRoot, $_); sha256=(Get-FileHash -LiteralPath $_ -Algorithm SHA256).Hash.ToLowerInvariant()}
    })
}
$before = Get-Identity
$before | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $outDir 'source_identity_before.json') -Encoding utf8
git -C $repoRoot rev-parse HEAD | Set-Content -LiteralPath (Join-Path $outDir 'head_before.txt')
git -C $repoRoot status --porcelain=v1 | Set-Content -LiteralPath (Join-Path $outDir 'git_status_before.txt')
$env:OPENBLAS_NUM_THREADS = '8'
$env:GKSwstype = '100'
$env:JUBAT_SNAPSHOT_CYCLES = ''
$arguments = @('-t8', '--startup-file=no', '--project=.', ('"' + $runner + '"'), ('"' + $outDir + '"'))
$commandText = '"' + $juliaExe + '" ' + ($arguments -join ' ')
$commandText | Set-Content -LiteralPath (Join-Path $outDir 'command.txt')
@{OPENBLAS_NUM_THREADS=$env:OPENBLAS_NUM_THREADS; GKSwstype=$env:GKSwstype; JUBAT_SNAPSHOT_CYCLES=$env:JUBAT_SNAPSHOT_CYCLES; JUBAT_ARC_CORRECTOR=$env:JUBAT_ARC_CORRECTOR} | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $outDir 'environment.json')
Write-Output "RUN_ID=$runId OUTPUT=$outDir COMMAND=$commandText"
$startedAt = [DateTimeOffset]::Now.ToString('o')
$watch = [System.Diagnostics.Stopwatch]::StartNew()
$process = Start-Process -FilePath $juliaExe -ArgumentList $arguments -WorkingDirectory $repoRoot -WindowStyle Hidden -PassThru -RedirectStandardOutput (Join-Path $outDir 'stdout.log') -RedirectStandardError (Join-Path $outDir 'stderr.log')
$process.WaitForExit()
$watch.Stop()
$process.Refresh()
$exitCode = $process.ExitCode
$after = Get-Identity
$after | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $outDir 'source_identity_after.json') -Encoding utf8
git -C $repoRoot rev-parse HEAD | Set-Content -LiteralPath (Join-Path $outDir 'head_after.txt')
git -C $repoRoot status --porcelain=v1 | Set-Content -LiteralPath (Join-Path $outDir 'git_status_after.txt')
$changed = @(Compare-Object ($before | ConvertTo-Json -Compress) ($after | ConvertTo-Json -Compress))
@{started_at=$startedAt; finished_at=[DateTimeOffset]::Now.ToString('o'); process_wall_s=$watch.Elapsed.TotalSeconds; exit_code=$exitCode; source_identity_unchanged=($changed.Count -eq 0); command=$commandText} | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $outDir 'process_timing.json') -Encoding utf8
Write-Output "RUN_COMPLETE exit_code=$exitCode process_wall_s=$($watch.Elapsed.TotalSeconds) source_identity_unchanged=$($changed.Count -eq 0)"
if ($changed.Count -ne 0) { throw 'source identity changed during benchmark' }
if ($exitCode -ne 0) { throw "Julia failed with exit code $exitCode; see $outDir" }
