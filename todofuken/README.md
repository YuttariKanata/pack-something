# Todofuken Packing solver

This directory contains the official offline checker/starter plus a vibration-based local-search prototype.

## Run

From this directory:

~~~powershell
uv run python .\vibrate.py .\submission.csv --seconds 300 --seed 20261219
~~~

The optimizer writes its best valid layout and preview to **results/vibration/**:

- **best.csv**: normalized official submission CSV
- **best.png**: official-checker rendering
- **best.json**: run metadata and score

Then independently recheck the result:

~~~powershell
uv run python .\metric.py .\results\vibration\best.csv --png .\results\vibration\verified.png
~~~

Run the regression tests from the repository root:

~~~powershell
uv run python -m unittest discover -s tests -p "test_todofuken_vibration.py"
~~~

## Search model

- The state is always represented on the official 0.01 km / 0.01 degree grid.
- Proposals move either one prefecture or an automatically selected pair/triple as a rigid group.
- Group candidates are rebuilt from the current near-parallel boundary contacts. They are temporary move units, not connected components or permanent clusters.
- Each proposed move is checked against all affected prefectures with the exact polygon-overlap predicate from metric.py.
- A simulated-annealing acceptance rule permits occasional non-improving moves. A separate axis-compression move periodically tries to shrink the larger side of the bounding box without scaling any prefecture.
- The best candidate is saved only after metric.judge accepts it. The optimizer also reloads and rechecks best.csv at the end.

The contact score is only a group-selection heuristic. The official metric remains authoritative for validity and score.

## Current limitations

This is the first executable prototype, not a claim of a strong final solver. It performs rigid perturbations around the supplied layout; it does not yet perform local pair reassembly from scratch, continuous collision resolution, or a global packing proof. Benchmark it against the 783.47 km seed before tuning the move schedule.
