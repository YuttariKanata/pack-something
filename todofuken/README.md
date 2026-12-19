# Todofuken Packing solver

This directory contains the official offline checker/starter and experimental local-search solvers.

## Recommended next experiment: smoothed outline + virtual thickness

Start from the 763.63 km compaction result:

~~~powershell
uv run python .\softpack.py .\results\compact\best.csv --output-dir .\results\softpack --seconds 600 --seed 20261222
~~~

The optimizer writes:

- **results/softpack/best.csv**: best official-valid layout
- **results/softpack/best.png**: official-checker rendering
- **results/softpack/best.json**: stage and score metadata

No additional Python packages are required. The smoothed proxy outlines use a cyclic low-pass filter on the original vertices. The virtual shell thickness is represented as a target clearance of twice the per-piece thickness. A quadratic penalty creates approximate repulsive contact forces and torques when smoothed boundaries are closer than that target.

### Continuation schedule

| Stage | Smoothing passes | Virtual thickness per piece |
|---|---:|---:|
| Rounded / thick | 4 | 0.50 km |
| Rounded / medium | 3 | 0.30 km |
| Light smoothing | 2 | 0.15 km |
| Almost real | 1 | 0.05 km |
| Real-outline shake | 0 | 0 km |

Smoothing changes only a temporary proxy used to estimate contacts. The actual prefectures are always rigid and retain their original outlines. Every proposed real pose is checked with the official `metric.py` overlap predicate.

Only up to two disjoint pairs that are already in actual contact may be moved as rigid groups. All other prefectures move independently.

This is a continuation-style soft-contact heuristic inspired by particle-packing methods. It is not an exact frictionless rigid-body simulation or a proof of mechanical jamming. The final stage removes the virtual shell and performs a small vibration using the original outlines.

Validate independently:

~~~powershell
uv run python .\metric.py .\results\softpack\best.csv --png .\results\softpack\verified.png
~~~

## Previous experiment: compaction + collision-limited sliding

~~~powershell
uv run python .\compact.py .\submission.csv --output-dir .\results\compact --seconds 300 --seed 20261220
~~~

The reported 300-second run improved the greedy 783.47 km seed to 763.63 km. This remains the baseline for the continuation experiment.

## Tests

Run from the repository root:

~~~powershell
uv run python -m unittest discover -s tests -p "test_todofuken_*.py"
~~~

## Earlier prototype

- `vibrate.py`: first pair/triple rigid-vibration prototype; retained for comparison.
- `compact.py`: compaction-first prototype, with at most two true contact pairs and collision-limited sliding.
- `softpack.py`: smoothed-outline continuation with virtual thickness and force/torque-biased vibration.
