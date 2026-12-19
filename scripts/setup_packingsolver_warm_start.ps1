#requires -Version 7.0
$ErrorActionPreference = "Stop"

$repoRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$solverDir = Join-Path $repoRoot ".deps\packingsolver"
$patchPath = Join-Path $repoRoot "patches\packingsolver-0.1.1459-warm-start.patch"
$solverCommit = "dec0897426c7c2e75d0118cbb544a10f54f821e0"
$solverUrl = "https://github.com/fontanf/packingsolver.git"

if (-not (Get-Command cmake -ErrorAction SilentlyContinue)) {
    throw "CMake 3.28以上が必要です。CMakeをインストールしてPATHを通してください。"
}

$cmakeLine = (cmake --version | Select-Object -First 1)
if ($cmakeLine -notmatch "cmake version (\d+)\.(\d+)") {
    throw "CMakeのバージョンを判定できません: $cmakeLine"
}
$cmakeMajor = [int]$Matches[1]
$cmakeMinor = [int]$Matches[2]
if (($cmakeMajor -lt 3) -or ($cmakeMajor -eq 3 -and $cmakeMinor -lt 28)) {
    throw "CMake 3.28以上が必要です。検出値: $cmakeLine"
}

if (-not (Test-Path $patchPath)) {
    throw "パッチが見つかりません: $patchPath"
}

New-Item -ItemType Directory -Force (Split-Path $solverDir -Parent) | Out-Null

if (-not (Test-Path (Join-Path $solverDir ".git"))) {
    if (Test-Path $solverDir) {
        throw "$solverDir は存在しますがGitリポジトリではありません。内容を確認してから移動してください。"
    }
    git clone --filter=blob:none --no-checkout $solverUrl $solverDir
    if ($LASTEXITCODE -ne 0) {
        throw "PackingSolverのcloneに失敗しました。"
    }
} else {
    # 前回このスクリプトが適用した変更だけを戻してから、固定commitに合わせる。
    git -C $solverDir apply --reverse --check $patchPath 2>$null
    if ($LASTEXITCODE -eq 0) {
        git -C $solverDir apply --reverse $patchPath
        if ($LASTEXITCODE -ne 0) {
            throw "PackingSolverパッチを元に戻せませんでした。"
        }
    }
    git -C $solverDir checkout -- python/packingsolver/_version.py
    if ($LASTEXITCODE -ne 0) {
        throw "PackingSolverのversionファイルを復元できませんでした。"
    }
}

git -C $solverDir fetch --depth 1 origin $solverCommit
if ($LASTEXITCODE -ne 0) {
    throw "PackingSolverの指定commitを取得できませんでした。"
}
git -C $solverDir checkout --detach $solverCommit
if ($LASTEXITCODE -ne 0) {
    throw "PackingSolverを指定commitに切り替えられませんでした。"
}

# uv.lockのバージョンと、ローカルビルドする配布物のバージョンを一致させる。
$versionPath = Join-Path $solverDir "python\packingsolver\_version.py"
[System.IO.File]::WriteAllText(
    $versionPath,
    '__version__ = "0.1.1459"' + "`n",
    [System.Text.UTF8Encoding]::new($false)
)

git -C $solverDir apply --check $patchPath
if ($LASTEXITCODE -ne 0) {
    throw "PackingSolverへのwarm-startパッチが適用できません。ソースcommitを確認してください。"
}
git -C $solverDir apply $patchPath
if ($LASTEXITCODE -ne 0) {
    throw "PackingSolverへのwarm-startパッチ適用に失敗しました。"
}

Write-Host "PackingSolver warm-start source prepared."
Write-Host "Source: $solverDir"
Write-Host "Commit: $solverCommit"
Write-Host "C++ compiler: $((Get-Command cl -ErrorAction SilentlyContinue).Source)"

# ここでC++拡張を含めてローカル版PackingSolverをビルド・インストールする。
uv sync --no-cache
if ($LASTEXITCODE -ne 0) {
    throw "uv sync / PackingSolverのネイティブビルドに失敗しました。CMakeとC++ビルド環境を確認してください。"
}

uv run --no-sync python -c "import packingsolver.irregular as p; assert hasattr(p, 'local_search_warm_start'); print('local_search_warm_start: OK')"
if ($LASTEXITCODE -ne 0) {
    throw "warm-start APIのimport確認に失敗しました。"
}

Write-Host "セットアップ完了。todofuken/packingsolver_warm_start.py を実行できます。"
