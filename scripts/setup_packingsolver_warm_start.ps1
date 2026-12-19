[CmdletBinding()]
param(
    [string]$PythonVersion = "3.15.3"
)

$ErrorActionPreference = "Stop"

$Root = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$Patch = Join-Path $Root "patches\packingsolver-0.1.1459-warm-start.patch"
$WorkRoot = Join-Path $env:LOCALAPPDATA "pack-something\packingsolver-warm-start"
$SolverDir = Join-Path $WorkRoot "packingsolver"
$VenvDir = Join-Path $WorkRoot "venv"
$PythonExe = Join-Path $VenvDir "Scripts\python.exe"
$SolverCommit = "dec0897426c7c2e75d0118cbb544a10f54f821e0"

function Invoke-Checked {
    param(
        [Parameter(Mandatory = $true)][string]$File,
        [Parameter(Mandatory = $true)][string[]]$Arguments
    )
    & $File @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "Command failed ($LASTEXITCODE): $File $($Arguments -join ' ')"
    }
}

if (-not (Get-Command git -ErrorAction SilentlyContinue)) {
    throw "git が見つかりません。Git for Windows を PATH に追加してください。"
}
if (-not (Get-Command uv -ErrorAction SilentlyContinue)) {
    throw "uv が見つかりません。"
}
if (-not (Test-Path $Patch)) {
    throw "パッチが見つかりません: $Patch"
}

New-Item -ItemType Directory -Force -Path $WorkRoot | Out-Null

if (-not (Test-Path (Join-Path $SolverDir ".git"))) {
    if (Test-Path $SolverDir) {
        throw "PackingSolver の作業先が既に存在しますが Git リポジトリではありません: $SolverDir"
    }
    Invoke-Checked git @("clone", "https://github.com/fontanf/packingsolver.git", $SolverDir)
}

$Head = (& git -C $SolverDir rev-parse HEAD).Trim()
if ($LASTEXITCODE -ne 0) {
    throw "PackingSolver の Git HEAD を取得できません。"
}
if ($Head -ne $SolverCommit) {
    $Status = (& git -C $SolverDir status --porcelain).Trim()
    if ($Status) {
        throw "PackingSolver clone に未コミット変更があります。内容を確認してから再実行してください。"
    }
    Invoke-Checked git @("-C", $SolverDir, "fetch", "origin", $SolverCommit)
    Invoke-Checked git @("-C", $SolverDir, "checkout", "--detach", $SolverCommit)
}

$BindingFile = Join-Path $SolverDir "python\src\irregular.cpp"
$AlreadyPatched = Select-String -Path $BindingFile -Pattern "local_search_with_initial_solution" -Quiet
if (-not $AlreadyPatched) {
    Invoke-Checked git @("-C", $SolverDir, "apply", "--check", $Patch)
    Invoke-Checked git @("-C", $SolverDir, "apply", $Patch)
}

# Keep this build isolated from the project's .venv and uv.lock.
if (-not (Test-Path $PythonExe)) {
    Invoke-Checked uv @("venv", $VenvDir, "--python", $PythonVersion)
}

Invoke-Checked uv @("pip", "install", "--python", $PythonExe, "scikit-build-core>=0.11", "cmake>=3.28")
$env:PATH = (Join-Path $VenvDir "Scripts") + ";" + $env:PATH
$BuildDir = Join-Path $env:TEMP "packingsolver-warm-start-build"

Invoke-Checked uv @(
    "pip", "install",
    "--python", $PythonExe,
    "--no-build-isolation",
    "--reinstall",
    "-Cbuild-dir=$BuildDir",
    "--editable", $SolverDir
)

Invoke-Checked $PythonExe @(
    "-c",
    "import packingsolver.irregular as psi; assert hasattr(psi, 'local_search_with_initial_solution'); print('warm-start binding: OK')"
)

Write-Host ""
Write-Host "セットアップ完了。プロジェクトの pyproject.toml / uv.lock / .venv は変更していません。"
Write-Host "Python: $PythonExe"
Write-Host "PackingSolver source: $SolverDir"
Write-Host "次の実行例:"
Write-Host "  & `"$PythonExe`" .\todofuken\packingsolver_warm_start.py --seconds 300 --restarts 3 --max-levels 10"
