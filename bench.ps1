#requires -Version 5
<#
.SYNOPSIS
    Nsight Compute kernel-bench wrapper for LJPartSim. See docs/kernel_bench_spec.md.

.DESCRIPTION
    Runs SimTests.exe in `bench` mode under `ncu` and captures EITHER one kernel
    (-Kernel <OperationName>) OR a whole NVTX phase (-Phase <key>), K times, exporting
    .ncu-rep files to D:\Docs\Nsight\LjPartSim with the spec's naming scheme.

    The GPU clock MUST be externally locked first (e.g. `nvidia-smi -lgc 1800`). The
    bench binary validates the clock via NVML and aborts if it is not at the target;
    this script surfaces that as a failed run.

.EXAMPLE
    .\bench.ps1 -Substance water -Density 1.0 -Kernel LJInteractionFusedOperation

.EXAMPLE
    .\bench.ps1 -Substance benzene -Density 0.5 -Phase lj_forces -Runs 3

.EXAMPLE
    .\bench.ps1 -Substance water -Density 0.1 -Kernel BuildBasePairListOperation -Set duration
#>
[CmdletBinding(DefaultParameterSetName = 'Kernel')]
param(
    [Parameter(Mandatory)][ValidateSet('water', 'benzene')]
    [string]$Substance,

    [Parameter(Mandatory)][ValidateRange(0.01, 1.0)]
    [double]$Density,

    [Parameter(Mandatory, ParameterSetName = 'Kernel')]
    [string]$Kernel,

    [Parameter(Mandatory, ParameterSetName = 'Phase')]
    [ValidateSet('molecular_preparation', 'lj_preparation', 'lj_forces', 'molecular_integration')]
    [string]$Phase,

    [int]$Runs = 3,

    # 'full' = --set full (includes Speed-Of-Light; spec headline). 'duration' = fast Duration-only.
    [ValidateSet('full', 'duration')]
    [string]$Set = 'full',

    # Phase mode: cap profiled launches in the range (0 = no cap). Kernel mode always uses 1.
    [int]$Count = 0,

    # Optional tag appended to the export filename (e.g. a build id like 'dl0.30'), so
    # reports of the same scenario from different builds do not collide.
    [string]$Tag = ''
)

$ErrorActionPreference = 'Stop'

# --- paths ---
$repo   = Split-Path -Parent $MyInvocation.MyCommand.Path
$exeDir = Join-Path $repo 'x64\Release'
$exe    = Join-Path $exeDir 'SimTests.exe'
$outDir = 'D:\Docs\Nsight\LjPartSim'

if (-not (Get-Command ncu -ErrorAction SilentlyContinue)) { throw "ncu not on PATH." }
if (-not (Test-Path $exe)) { throw "SimTests.exe not found at $exe - build Release first." }
New-Item -ItemType Directory -Force $outDir | Out-Null

# --- metric set ---
$setArgs = if ($Set -eq 'full') { @('--set', 'full') } else { @('--metrics', 'gpu__time_duration.sum') }

# --- selector + export-name token ---
if ($PSCmdlet.ParameterSetName -eq 'Kernel') {
    $selArgs = @('--kernel-name-base', 'demangled', '-k', "regex:$Kernel", '-c', '1')
    $token   = $Kernel
}
else {
    $selArgs = @('--nvtx', '--nvtx-include', "$Phase/")
    if ($Count -gt 0) { $selArgs += @('-c', "$Count") }
    $token   = "phase-$Phase"
}

# InvariantCulture -> always a '.' decimal separator (filename AND the atof arg passed to
# SimTests.exe). A locale comma here would mis-parse e.g. 0,50 as 0 in C's atof.
$densStr = $Density.ToString('0.00', [System.Globalization.CultureInfo]::InvariantCulture)
$base    = '{0}_d{1}__{2}' -f $Substance, $densStr, $token
if ($Tag) { $base = '{0}__{1}' -f $base, $Tag }

Write-Host "Bench: $Substance d=$densStr  selector=$token  set=$Set  runs=$Runs" -ForegroundColor Cyan

Push-Location $exeDir
try {
    for ($k = 1; $k -le $Runs; $k++) {
        $export  = Join-Path $outDir ('{0}__run{1}' -f $base, $k)
        $ncuArgs = @('--profile-from-start', 'off') + $selArgs + @('--clock-control', 'none') + $setArgs +
                   @('--export', $export, '--force-overwrite', '--', $exe, 'bench', $Substance, $densStr)

        Write-Host "[$k/$Runs] ncu $($ncuArgs -join ' ')" -ForegroundColor DarkGray
        & ncu @ncuArgs
        if ($LASTEXITCODE -ne 0) {
            throw "ncu run $k failed (exit $LASTEXITCODE). Clock unlocked (gate abort) or no kernel matched?"
        }
        Write-Host "[$k/$Runs] -> $export.ncu-rep" -ForegroundColor Green
    }
}
finally {
    Pop-Location
}

Write-Host "Done. $Runs report(s) in $outDir" -ForegroundColor Cyan
