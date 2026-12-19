# 都道府県パッキング: world-record warm start

これは `todofuken/results/world-record/seed.csv` を PackingSolver の初期解として読み込み、47県すべてを移動可能な状態で `local_search()` に渡すためのローカル用ファイル一式です。

- リポジトリのブランチ、リモート、PRは操作しません。
- 元の `seed.csv` は読み取り専用です。
- `pyproject.toml`、`uv.lock`、プロジェクトの `.venv` は変更しません。
- PackingSolver の改変ソースと専用 venv は `%LOCALAPPDATA%\pack-something\packingsolver-warm-start` に置きます。

## 配置

ZIPの中身を `pack-something` リポジトリのルートへ展開してください。次の構成になります。

```text
pack-something/
  patches/packingsolver-0.1.1459-warm-start.patch
  scripts/setup_packingsolver_warm_start.ps1
  todofuken/packingsolver_warm_start.py
```

## 1. C++ バインディングのビルド

PowerShell 7でリポジトリのルートから実行します。

```powershell
pwsh .\scripts\setup_packingsolver_warm_start.ps1
```

この処理は PackingSolver のソースを指定コミットにチェックアウトし、`local_search_with_initial_solution` を公開する小さなパッチを当て、専用Python環境でビルドします。ビルドには Git、uv、CMake 3.28以降、Windows用C++コンパイラ（Visual Studio Build Tools等）が必要です。

最後に `warm-start binding: OK` と表示されれば拡張のビルドと import は確認できています。

## 2. 探索

```powershell
$py = Join-Path $env:LOCALAPPDATA 'pack-something\packingsolver-warm-start\venv\Scripts\python.exe'
& $py .\todofuken\packingsolver_warm_start.py `
    --start-size 698.24 `
    --step 0.01 `
    --max-levels 10 `
    --seconds 300 `
    --restarts 3 `
    --output-dir .\todofuken\results\world-record-warm-start
```

探索は 698.24 km の正方形から始め、実行可能解が得られるたびに一辺を 0.01 km 縮めます。各サイズで乱数 seed を変えた独立 restart を指定回数すべて実行します。次のサイズへ渡す配置は、Solverの外接矩形の辺長が小さいものを選び、同程度なら公式 metric が VALID としたものを優先します。各 restart は最大 `--seconds` 秒です。

`--max-failed -1` が既定値で、各 restart の時間制限に達するまで local search 内部の摂動・再分離を続けます。これは県を固定する操作ではなく、全47県を移動可能な初期解として渡します。

## 3. 出力と判定

`todofuken/results/world-record-warm-start/` 以下にレベルごとの診断データが出ます。最初に世界記録 seed を `best.csv` と `best.png` に複製します。その後、公式 `metric.py` で `VALID` となり、seed より良い候補が見つかれば更新します。公式判定に失敗した候補は `candidate-raw.csv` として残します。

注意: PackingSolver内部の実行可能性と公式 `metric.py` の判定は別です。最終成績は必ず `metric.py` の `VALID` と score で判断してください。
