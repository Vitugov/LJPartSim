# Type-palette ncu campaign (docs/type_palette_plan.md §7 step 7).
# Usage:  .\palette_ncu.ps1 -Label base -Runs 4
# Captures ONE full SimAPI_Update (SimTests ncufull) for Benzene (type 5, 6 sites)
# and Water (type 3, 1 site), ~1M LJ sites each, Runs times per scene, into
#   ncu_reports\palette_<Label>_<scene>_r<i>_raw.csv
# Same metric set as build_ab.ps1 + local-memory traffic (owner rule).
param(
    [string]$Label = "base",
    [int]$Runs = 4
)
$ErrorActionPreference = "Stop"
$ncu = "C:\Program Files\NVIDIA Corporation\Nsight Compute 2025.4.1\target\windows-desktop-win7-x64\ncu.exe"
$repo = Resolve-Path (Join-Path $PSScriptRoot "..")
$exeDir = Join-Path $repo "x64\Release"
$out = Join-Path $repo "ncu_reports"
$metrics = @(
    "gpu__time_duration.sum",
    "launch__registers_per_thread",
    "launch__shared_mem_per_block_dynamic",
    "launch__shared_mem_per_block_static",
    "launch__occupancy_limit_shared_mem",
    "launch__occupancy_limit_registers",
    "launch__occupancy_limit_warps",
    "launch__occupancy_limit_blocks",
    "sm__warps_active.avg.pct_of_peak_sustained_active",
    "sm__maximum_warps_per_active_cycle_pct",
    "sm__throughput.avg.pct_of_peak_sustained_elapsed",
    "gpu__compute_memory_throughput.avg.pct_of_peak_sustained_elapsed",
    "l1tex__t_sectors_pipe_lsu_mem_local_op_ld.sum",
    "l1tex__t_sectors_pipe_lsu_mem_local_op_st.sum"
) -join ","

Push-Location $exeDir
try {
    foreach ($scene in @(@{ name = "benzene"; type = 5 }, @{ name = "water"; type = 3 })) {
        for ($i = 1; $i -le $Runs; $i++) {
            $csv = Join-Path $out ("palette_{0}_{1}_r{2}_raw.csv" -f $Label, $scene.name, $i)
            Write-Host ("[{0}] {1} run {2} -> {3}" -f (Get-Date -Format HH:mm:ss), $scene.name, $i, $csv)
            & $ncu --profile-from-start off --metrics $metrics --csv .\SimTests.exe ncufull $scene.type | Out-File -Encoding utf8 $csv
        }
    }
} finally { Pop-Location }
Write-Host "done"
