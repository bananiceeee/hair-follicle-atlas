$ErrorActionPreference = 'Stop'
$velocityPython = 'D:/Desktop/water/AROH_thesis_archive/.runtime/velocity_py312/Scripts/python.exe'
$velocityScript = Join-Path $PSScriptRoot '12_refresh_velocity_current_annotation.py'
if (-not (Test-Path -LiteralPath $velocityPython)) {
    throw 'Missing local velocity Python environment; see README.md.'
}
& $velocityPython $velocityScript
if ($LASTEXITCODE -ne 0) { throw "Velocity refresh failed with exit code $LASTEXITCODE" }
