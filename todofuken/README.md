# Todofuken Packing solver

This directory contains the official offline checker/starter and two experimental local-search solvers.

## Recommended experiment: compaction first

From this directory:

~~~powershell
uv run python .\compact.py .\submission.csv --seconds 300 --seed 20261220
~~~

The optimizer writes its best valid layout and preview to **results/compact/**:

- **best.csv**: official submission CSV
- **best.png**: official-checker rendering
- **best.json**: run metadata and score

Then independently recheck the result:

~~~powershell
uv run python .\metric.py .\results\compact\best.csv --png .\results\compact\verified.png
~~~

The approach is intentionally asymmetric:

1. Every prefecture is initially an independent piece.
2. Repeatedly contract the positions toward the current layout center. Each prefecture is translated; no polygon is scaled.
3. Explicitly approach one of the strongest nearby pairs to create real contacts.
4. Only after a pair is actually touching with a sufficiently long parallel boundary can it be locked as a rigid pair. At most two disjoint pairs are locked at once.
5. Most vibration moves still affect one prefecture. A locked pair is occasionally moved as one rigid body.
6. Rebuild the contact pairs as the layout changes.

This deliberately avoids connected-component clustering and groups of three or more.

## Previous prototype

`vibrate.py` is the first pair/triple vibration prototype. It is retained for comparison, but `compact.py` is the current experiment because the original greedy seed has no actual contacts.

## Official validation

Always validate the saved CSV with the official checker:

~~~powershell
uv run python .\metric.py .\results\compact\best.csv --png .\results\compact\verified.png
~~~

Run both regression test files from the repository root:

~~~powershell
uv run python -m unittest discover -s tests -p "test_todofuken_*.py"
~~~

The contact score is a heuristic for selecting candidate pairs. The official metric remains authoritative for validity and score.
