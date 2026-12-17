# Steady-state timing of the full update with a log of GPU clocks, power and temperature.
#
# Runs `SimTests.exe time <type> <timed> <sites> <warmup>` (uniform fill at 0.95 of the
# maximum fill density, temperature factor 5, no gravity, static camera) and, in parallel,
# samples nvidia-smi every 500 ms into a CSV. A laptop GPU can run a two-second burst at
# full power and then settle into a power or thermal limit, so a throughput number is
# only meaningful together with what the clock and the power did during the run.
#
# Usage (from anywhere; the binaries must be built, Release x64):
#   tools\time_steady.ps1 -Type 5 -Sites 800000 -Timed 5000 -Label benzene_800k
#   tools\time_steady.ps1 -Type 3 -Sites 800000 -Timed 5000 -Label water_800k
#
# Type 5 = Benzene (6 LJ sites per molecule), type 3 = Water (1 site). Choose -Timed so
# that the timed loop lasts 40 s or more. Output: <OutDir>\<Label>.txt (the benchmark's
# own output) and <OutDir>\<Label>_gpu.csv (the nvidia-smi samples), plus a summary.
param(
    [int]$Type = 5,
    [int]$Sites = 800000,
    [int]$Timed = 5000,
    [int]$Warmup = 200,
    [string]$Label = "run",
    [string]$OutDir = ""
)

$repo = Resolve-Path (Join-Path $PSScriptRoot "..")
$exeDir = Join-Path $repo "x64\Release"
if (-not (Test-Path (Join-Path $exeDir "SimTests.exe"))) { Write-Host "SimTests.exe not found in $exeDir - build the solution first"; exit 1 }
if (-not $OutDir) { $OutDir = Join-Path $repo "test_out\time_steady" }
New-Item -ItemType Directory -Force $OutDir | Out-Null
$txt = Join-Path $OutDir "$Label.txt"
$csv = Join-Path $OutDir "${Label}_gpu.csv"
$csvErr = Join-Path $OutDir "${Label}_gpu.err"

$fields = "timestamp,clocks.sm,clocks.mem,power.draw,temperature.gpu,utilization.gpu,pstate,clocks_event_reasons.active"
$logger = Start-Process -FilePath "nvidia-smi" -ArgumentList @("--query-gpu=$fields", "--format=csv,nounits", "-lms", "500") `
    -RedirectStandardOutput $csv -RedirectStandardError $csvErr -PassThru -WindowStyle Hidden
Start-Sleep -Seconds 3     # a few idle samples before the run

Push-Location $exeDir
try { $benchOutput = & .\SimTests.exe time $Type $Timed $Sites $Warmup }
finally { Pop-Location }
$benchOutput | Out-File -FilePath $txt -Encoding utf8     # plain UTF-8, not PowerShell's default UTF-16

Start-Sleep -Seconds 2
if (-not $logger.HasExited) { Stop-Process -Id $logger.Id -Force }
Remove-Item $csvErr -ErrorAction SilentlyContinue

# Summary: the benchmark lines and the GPU state while it was loaded (utilization >= 90 %).
Get-Content $txt | Where-Object { $_ -match "filled molecules|warmup=|by chunk|chunk spread|^ROW" } | ForEach-Object { Write-Host $_ }
$rows = Import-Csv $csv
$names = $rows[0].PSObject.Properties.Name
$col = @{}
foreach ($n in $names) {
    if ($n -match "clocks.*sm") { $col.sm = $n } elseif ($n -match "clocks.*mem") { $col.mem = $n }
    elseif ($n -match "power") { $col.pw = $n } elseif ($n -match "temperature") { $col.t = $n }
    elseif ($n -match "utilization") { $col.u = $n } elseif ($n -match "reasons") { $col.r = $n }
}
$loaded = $rows | Where-Object { [double]($_.($col.u)) -ge 90 }
function Stat($values) {
    $v = $values | ForEach-Object { [double]$_ } | Sort-Object
    if (-not $v) { return "n/a" }
    $v = @($v); "min {0:N0}  median {1:N0}  max {2:N0}" -f $v[0], $v[[int]($v.Count / 2)], $v[-1]
}
Write-Host ("  GPU samples: {0} total, {1} under load (utilization >= 90 %)" -f @($rows).Count, @($loaded).Count)
Write-Host ("  SM clock, MHz     : " + (Stat ($loaded | ForEach-Object { $_.($col.sm) })))
Write-Host ("  memory clock, MHz : " + (Stat ($loaded | ForEach-Object { $_.($col.mem) })))
Write-Host ("  board power, W    : " + (Stat ($loaded | ForEach-Object { $_.($col.pw) })))
Write-Host ("  temperature, C    : " + (Stat ($loaded | ForEach-Object { $_.($col.t) })))
Write-Host ("  clock event reasons under load: " + ((($loaded | ForEach-Object { $_.($col.r).Trim() } | Group-Object | ForEach-Object { "{0} x{1}" -f $_.Name, $_.Count }) -join ", ")))
Write-Host "  files: $txt ; $csv"
