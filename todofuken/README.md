# Todofuken Packing solver

This directory contains the official offline checker/starter and experimental local-search solvers.

## Recommended experiment: compaction + collision-limited sliding

Start from the best layout produced by the previous run (not the original greedy seed):

~~~powershell
uv run python .\compact.py .\results\compact\best.csv --output-dir .\results\compact-slide --seconds 600 --seed 20261221
~~~

The optimizer writes its best valid layout and preview to **results/compact-slide/**:

- **best.csv**: official submission CSV
- **best.png**: official-checker rendering
- **best.json**: run metadata and score

The new version adds collision-limited sliding. It chooses one prefecture, selects a direction, advances in bounded increments, and refines the last valid position immediately before the first detected collision. It also performs more individual rotations. The move is still checked with the official polygon-overlap predicate, and the prefecture itself is never scaled.

The larger structure remains:
1. Individual pieces are the default move unit.
2. Global contraction repeatedly moves pieces toward the layout center.
3. A few promising near pairs are explicitly approached.
4. Only actually touching, sufficiently parallel pairs can become rigid groups. At most two disjoint pairs are locked at once.
5. All other pieces keep moving individually.

## Official validation

~~~powershell
uv run python .\metric.py .\results\compact-slide\best.csv --png .\results\compact-slide\verified.png
~~~

To evaluate the supplied world-record layout with the same local checker, pass its URL directly:

~~~powershell
uv run python .\metric.py "PASTE_THE_TP1_URL_HERE"
~~~

## Tests

Run from the repository root:

~~~powershell
uv run python -m unittest discover -s tests -p "test_todofuken_*.py"
~~~

## Earlier prototypes

- `vibrate.py`: first pair/triple rigid-vibration prototype; retained for comparison.
- `compact.py`: compaction-first prototype, with at most two true contact pairs and collision-limited sliding.
