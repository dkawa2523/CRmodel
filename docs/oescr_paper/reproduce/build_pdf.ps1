param(
    [string]$Compiler = "tectonic"
)
$ErrorActionPreference = "Stop"
$paperRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$workspaceRoot = (Resolve-Path (Join-Path $paperRoot "..\..")).Path
$paperBuild = Join-Path $workspaceRoot ".local_outputs\paper_typeset"
New-Item -ItemType Directory -Force -Path $paperBuild | Out-Null
Push-Location $workspaceRoot
try {
    & $Compiler -X compile (Join-Path $paperRoot "manuscript\main.tex") --outdir $paperBuild --keep-logs
    if ($LASTEXITCODE -ne 0) { throw "PDF compilation failed; inspect the compiler log." }
} finally {
    Pop-Location
}
