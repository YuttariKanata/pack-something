# 世界記録seedからのwarm-start探索

この経路は、毎回ランダムに47県を並べるのではなく、
`todofuken/results/world-record/seed.csv` の配置をPackingSolverの
**可動アイテムからなる初期解**として読み込み、固定サイズの正方形に修復します。

## 1. セットアップ

このブランチではPackingSolverのC++ Pythonバインディングを拡張しているため、
最初にローカルソースからネイティブ拡張をビルドします。

PowerShell 7でリポジトリのルートから実行:

```powershell
pwsh -NoProfile -ExecutionPolicy Bypass -File .\scripts\setup_packingsolver_warm_start.ps1
```

CMake 3.28以上とC++ビルド環境が必要です。WindowsではVisual Studio C++ Build Toolsを
利用できるDeveloper PowerShellからの実行を推奨します。セットアップスクリプトは
PackingSolverのソースを `.deps/packingsolver` に取得し、固定commitにパッチを適用してから
`uv sync` でビルドします。

通常の `uv run` が依存関係を再同期してローカル拡張を置き換えないよう、
warm-startランナーは `--no-sync` を付けて実行します。

## 2. 最初の試行

世界記録seedは698.22 kmなので、まずは容器を698.20 kmにして、
0.02 kmだけ小さくした配置を修復できるか試します。

```powershell
uv run --no-sync python .\todofuken\packingsolver_warm_start.py `
    --seconds 300 `
    --spacing 0.01 `
    --seed 1 `
    --bin-size 698.20 `
    --output-dir .\todofuken\results\packingsolver\warm-start-seed1
```

このランナーは `Objective.Feasibility` を使います。通常の `OpenDimensionXY` 最適化では
内部の列詰め初期解が優先されることがあるため、固定サイズ容器でC++の
`local_search(..., initial_solution, ...)` を直接呼び、渡したseed配置から開始します。

## 3. seedを変えて再試行

各試行は世界記録seedから独立して開始し、乱数seedだけを変えます。
出力先は毎回別名にしてください。

```powershell
1..10 | ForEach-Object {
    $seed = $_
    uv run --no-sync python .\todofuken\packingsolver_warm_start.py `
        --seconds 300 `
        --spacing 0.01 `
        --seed $seed `
        --bin-size 698.20 `
        --output-dir ".\todofuken\results\packingsolver\warm-start-seed$seed"
}
```

公式判定で `VALID` になった `candidate.csv` だけを有効候補として扱います。
探索器の `solution.json` や表示上の境界寸法だけで記録更新とは判定しません。

## 4. 改善済み候補から続ける

有効候補が得られたら、そのCSVを次の初期解として指定できます。

```powershell
uv run --no-sync python .\todofuken\packingsolver_warm_start.py `
    --seed-csv .\todofuken\results\packingsolver\warm-start-seed1\candidate.csv `
    --seconds 300 `
    --spacing 0.01 `
    --seed 2 `
    --bin-size 698.10 `
    --output-dir .\todofuken\results\packingsolver\warm-start-from-seed1
```

`seed.csv` は読み込むだけで、上書きしません。初期解、instance、solver解、
公式判定CSV、PNGはすべて指定した出力先に保存します。
