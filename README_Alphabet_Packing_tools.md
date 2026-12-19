# Alphabet Packing: local search + Deepnest input

These scripts are intended to be copied into the existing project at `C:\Users\Y_K_\wsp2\pack`.
They use the existing official files without changing them:

- `data/shapes.json`
- `tools/official-checker/check.py`
- `results/site-best.csv` (valid seed, score 181.79 px)

## 1. Feasibility-preserving local search

Copy `local_search.py` to `scripts/local_search.py` and run from the project root:

```powershell
uv run python scripts/local_search.py
```

Defaults: 10 minutes, up to 50,000 proposals, U-T treated as a preferred local motif. Every move changes only one glyph or a 2–3 glyph neighborhood; all other glyphs remain at their exact current pose. It tests the official checker overlap predicate before accepting any move. The global best is separately retained and is never replaced by a worse score.

Results go to `results/local-search/`:

- `best.csv`, `best.png`, `best.ap1.txt`: best officially verified layout
- `current.csv`: current valid annealing state, used for resumption
- `seed.normalized.csv`: verified starting layout

Run again with the same command to resume from the saved current/best states. Use `--no-resume` to restart from `results/site-best.csv`. To run longer:

```powershell
uv run python scripts/local_search.py --seconds 3600 --iterations 300000
```

To include an additional rigid anchor motif, e.g. U-T and G-H:

```powershell
uv run python scripts/local_search.py --anchors UT,GH
```

This is a stochastic local-search heuristic, not a proof of improvement. It only preserves validity and the incumbent; it does not guarantee it will find a better score.

## 2. Deepnest Next input

Copy `deepnest_export.py` to `scripts/deepnest_export.py` and run:

```powershell
uv run python scripts/deepnest_export.py
```

The script creates `results/deepnest/alphabet-parts.svg` and 26 individual SVGs in `results/deepnest/parts/`. In Deepnest Next, import the combined SVG, add one square sheet of 181.79 x 181.79 mm, set part spacing to 0, select Bounding box mode, and try 360 rotations (experimental).

The SVGs contain the official glyph outer rings. Enclosed counters are filled, because the known counters are too small to contain another complete glyph. This makes the nesting model slightly more restrictive than the official rules, not less restrictive. The SVG is an optimization input only; any exported candidate must be reconstructed as per-letter rigid poses and validated with the official checker before submission.

Official file support and Deepnest Next options are described in its README: https://github.com/deepnest-next/deepnest
