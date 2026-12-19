# Todofuken Packing solver

This directory contains the official offline checker/starter and experimental local-search solvers.

## Recommended next experiment: smoothed outline + virtual thickness

This experiment starts from the 763.63 km compaction result and gradually removes its artificial smoothing and clearance shell.

First, from the repository root, update and install the dependency lock:

~~~powershell
uv lock
uv sync
~~~

Shapely is used only to construct the temporary smoothed outlines and calculate their distances. The official checker remains responsible for all real-piece collision decisions.

Then, from `todofuken/`:

~~~powershell
uv run python .\softpack.py .\results\compact\best.csv --output-dir .\results\softpack --seconds 600 --seed 20261222
~~~

The optimizer writes:

- **results/softpack/best.csv**: best official-valid layout
- **results/softpack/best.png**: official-checker rendering
- **results/softpack/best.json**: stage and score metadata

### Continuation schedule

The solver uses five stages:

| Stage | Smoothing radius | Virtual thickness per piece |
|---|---:|---:|
| Rounded / thick | 0.35 km | 0.50 km |
| Rounded / medium | 0.20 km | 0.30 km |
| Light smoothing | 0.08 km | 0.15 km |
| Almost real | 0 km | 0.05 km |
| Real-outline shake | 0 km | 0 km |

Smoothing uses a polygon opening, `buffer(-r).buffer(r)`, which removes small protrusions and notches from the *proxy geometry*. Virtual thickness is represented as a target clearance of twice the per-piece thickness. A quadratic penalty creates repulsive contact forces and torques when proxy boundaries are closer than that target.

Every real piece remains rigid. Every proposed pose is checked using the official `metric.py` overlap predicate. Only up to two disjoint pairs that are already in actual contact may be moved as rigid pairs; the other prefectures move independently.

This is a continuation-style, soft-contact heuristic inspired by particle-packing methods. It is not an exact physical simulation or a proof of mechanical jamming. The final stage removes the virtual shell and performs a small vibration using the original outlines.

Validate the saved result independently:

~~~powershell
uv run python .\metric.py .\results\softpack\best.csv --png .\results\softpack\verified.png
~~~

## Previous experiment: compaction + collision-limited sliding

~~~powershell
uv run python .\compact.py .\submission.csv --output-dir .\results\compact --seconds 300 --seed 20261220
~~~

This experiment improved the greedy 783.47 km seed to 763.63 km in the reported 300-second run. It remains the baseline for the new continuation solver.

## Tests

Run from the repository root:

~~~powershell
uv run python -m unittest discover -s tests -p "test_todofuken_*.py"
~~~

## Earlier prototype

- `vibrate.py`: first pair/triple rigid-vibration prototype; retained for comparison.
- `compact.py`: compaction-first prototype, with at most two true contact pairs and collision-limited sliding.
- `softpack.py`: smoothed-outline continuation with virtual thickness and force/torque-biased vibration.
