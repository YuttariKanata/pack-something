# Todofuken Packing solver

This directory contains the official offline checker/starter and experimental local-search solvers.

## Recommended experiment: multiscale reciprocal near-field search

Start from the 698.22 km world-record layout and use boundary interactions at kilometre scales:

~~~powershell
uv run python .\scale_solver.py .\results\world-record\seed.csv --output-dir .\results\scale-search --seconds 600 --seed 20261223
~~~

The solver writes:

- **results/scale-search/best.csv**: best official-valid layout found
- **results/scale-search/best.png**: official-checker rendering
- **results/scale-search/best.json**: score and search metadata

The original polygon boundaries are sampled along arclength (default maximum step 2 km). For each nearby prefecture pair, each sample is matched to its nearest point on the other complete boundary. A reciprocal attraction field then supplies translation and torque directions. Samples beyond the current influence radius are ignored; samples outside the current dead-zone distance are attracted, while the dead zone itself has no artificial force.

### Multiscale continuation

| Stage | Influence radius | Attraction dead zone |
|---|---:|---:|
| Long-range | 20 km | 5 km |
| Intermediate | 10 km | 2.5 km |
| Short-range | 5 km | 1 km |
| Jamming shake | 2 km | 0.25 km |

This is a sampled, approximate boundary-distance potential, not an exact evaluation of near-boundary arclength and not a frictionless rigid-body equilibrium solver. Its purpose is to guide the search toward long reciprocal near-boundary configurations before shrinking the interaction scale. The exact original shapes are always moved as rigid bodies; every proposed move is checked against the official overlap predicate, and every saved best is rechecked with metric.judge(). At a configurable interval, the solver also attempts a global contraction along the current longest axis and keeps it only when collision-free and the square side decreases. The current version also discovers up to 32 temporary near-contact pairs/triples (using the existing parallel-boundary heuristic), and moves selected groups rigidly together. Group translations can slide to the last collision-free point; group rotations are also proposed. The field-energy delta is recomputed for every pair touching a moved group. Logs separate group proposals, collision-valid group moves, accepted group moves, and contraction rejection counts. The best layout is ranked by the official square side, not by the near-field potential. The default collision-limited sliding probability is 0.55. Global contraction is attempted every 120 total iterations by default (the interval does not reset between stages); the log reports attempted and accepted contractions as `squeezes=accepted/attempted`. Tune this with `--slide-probability` and `--squeeze-every`.

Use --sample-km 1 for denser boundary sampling, or --sample-km 3 for a faster/coarser search. The default input is already results/world-record/seed.csv, so the positional input can be omitted.

Validate independently:

~~~
uv run python .\metric.py .\results\scale-search\best.csv --png .\results\scale-search\verified.png
~~~

## Previous continuation experiment: smoothed outline + virtual thickness

The earlier continuation prototype can still be run from the compaction result:

~~~
uv run python .\softpack.py .\results\compact\best.csv --output-dir .\results\softpack --seconds 600 --seed 20261222
~~~

It uses cyclically smoothed proxy outlines and a temporary virtual shell. This was useful as a prototype, but the world-record seed did not improve in the reported 600-second run. It is retained for comparison rather than recommended as the primary search.

## Previous experiment: compaction + collision-limited sliding

Run the earlier compaction-first baseline:

~~~powershell
uv run python .\compact.py .\submission.csv --output-dir .\results\compact --seconds 300 --seed 20261220
~~~

The reported 300-second run improved the greedy 783.47 km seed to 763.63 km. This result is retained as a compaction baseline; the multiscale search instead starts from the 698.22 km world-record seed.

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
