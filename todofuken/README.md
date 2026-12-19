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


## Curved boundary contact network

Analyze a placement with the full boundary geometry, rather than using the parallel-edge heuristic in scripts/analyze_contacts.py:

~~~powershell
uv run python .\contact_network.py .\results\world-record\seed.csv --csv .\results\world-record\contact-network.csv --json .\results\world-record\contact-network.json --top 64
~~~

The default radii are 0, 0.01, 0.03, 0.05, 0.10 and 0.25 km. Custom radii retain floating-point precision below 0.01 km; distances between segments need not lie on the vertex coordinate grid. For every prefecture pair, the analyzer computes the minimum segment-to-segment boundary distance and, in both directions, the boundary arclength lying within each radius of the other complete polyline. It analytically intersects each source segment with the radius-capsule of target segments, then unions the resulting parameter intervals on each source segment. This handles bent boundaries and avoids counting the same source-boundary portion more than once when it is near adjacent target segments. No parallel-angle test is used.

CSV fields a_near_km_R and b_near_km_R are the two directed near-boundary lengths at radius R; balanced_near_km_R is their minimum, a conservative measure of reciprocal proximity. a_fraction_R and b_fraction_R normalize those lengths by the corresponding full perimeter. The exact zero-radius lengths are reported as coincident_boundary_a_km and coincident_boundary_b_km. The CSV also reports a_run_count_R / b_run_count_R and a_longest_run_km_R / b_longest_run_km_R, which split the nearby boundary into connected runs along each closed perimeter. The JSON stores every run with its arclength start/end and length; a run crossing the ring's first-vertex seam has wraps=true and an end_km smaller than start_km. Zero-length point contacts are not counted as positive-length runs.

Exact contact features are classified as VV (vertex-vertex), VE (vertex-edge), and EE (edge-edge, including shared collinear segments). The JSON output also includes the contact coordinates / edge indices and a closest-point witness for each pair. Point contacts have zero coincident boundary length, as expected.

The old scripts/analyze_contacts.py remains useful for its narrow parallel-edge diagnostic, but its weighted_parallel_contact_km is not a measure of total curved proximity and should not be used to rank contact quality by itself.

Run tests from the repository root:

~~~powershell
uv run python -m unittest discover -s tests -p "test_todofuken_*.py"
~~~

### Nearest-boundary distance profiles

For selected pairs, export sampled nearest-point correspondences in both directions. For example, analyze the world-record layout at a 10 m proximity radius with a maximum 1 m sampling interval:

~~~powershell
uv run python .\contact_network.py .\results\world-record\seed.csv --csv .\results\world-record\contact-network-10m.csv --json .\results\world-record\contact-network-10m.json --profile-pair 群馬県 奈良県 --profile-pair 石川県 滋賀県 --profile-radius-km 0.010 --profile-step-m 1 --profile-csv .\results\world-record\contact-profiles-10m.csv --profile-json .\results\world-record\contact-profiles-10m.json
~~~

The profile CSV records each sampled source-boundary point, its nearest target-boundary projection, both perimeter arclength coordinates, edge indices and parameters, and the gap in metres. Profiles are computed in both directions because nearest-point correspondence need not be one-to-one. The JSON also reports the trapezoidal distance integral, ∫ d(s) ds, mean sampled gap, and per-run summaries. The integral has area units (m²), but is a boundary-gap proxy, not the exact area of the geometric void. Sampling spacing controls numerical integration accuracy; reduce --profile-step-m for a finer profile.
