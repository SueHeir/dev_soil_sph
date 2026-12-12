# Draft: offline SPHERIC Test 2 mass accounting

Baseline: 0dd6e173dd969eee53f793944c91029fd252944c. Prior diagnostic: a4e5b54.
This diagnostic tests recorded failures, not the solver. No fine trace is
available. Geometry alone cannot establish an exchange event or explain a panic.

Run from the repository root with Python 3.11+ (standard library only):

    python3 -B -m unittest discover -s examples/bench_spheric_test2 -p test_mass.py -v
    python3 -B examples/bench_spheric_test2/test_mass.py -v

A successful test run means the expected failures were reproduced.

## Required Apple Silicon traces

Supply all six local files under the repository root:
`target/coarse-{1,2,4}.csv` and `target/negctl-{1,2,4}.csv`. These are
untracked inputs. Missing files cause a test error, not a skip.

Per the supplied run history, mac-run jobs 116–121 used 0dd6e17 and the
corresponding coarse and zero-gravity configs, changing only processors_x
(1, 2 or 4), output path and run length (1,500 steps).
`test_apple_silicon_rank_trajectories` replays each file with 5,500 initial
particles at 0.125 kg each, a 0.0004 s step and a 0.005 s sampling target.
All 121 timestamp–mass pairs through 0.6000 s match the corresponding
archive prefix for each layout. Pressure equality is not tested.

Each coarse run first departs from 687.5000 kg at 0.3052 s and ends at
685.2500 kg (18 equivalents short, **0.327% drift FAIL**). All three
zero-gravity controls stay at 687.5000 kg. The deficit appears even with
one rank. These aggregate traces provide neither physical validation nor
proof of a loss mechanism.

## Archived evidence

- Coarse: 1,201 samples through 6 s; 687.5000 → 652.0000 kg.
  First observed decrease between 0.3000 and 0.3052 s; 221 decreasing
  intervals, net deficit 284 equivalents. Peak and final drift **5.164% FAIL**.
- Medium: 1,201 samples through 6 s; 678.8100 → 591.2598 kg.
  First observed decrease between 0.1050 and 0.1101 s; 855 decreasing
  intervals, net deficit 1,776 equivalents. Peak and final drift **12.898% FAIL**.
- Zero gravity: 401 samples through 2 s; 687.5000 kg throughout.
  No deficit, **0.000% mass drift PASS**. This is a negative control,
  not an independent validation case.

No sampled increases occurred. Changes within a sampling interval are
unobserved. Equivalent counts assume equal, unchanged particle masses;
they are not measurements of distinct IDs.

## Checks and source basis

- test_archived_runs compares peak absolute departure from initial mass
  divided by initial mass with [saved metrics](plots/spheric_test2_results.csv)
  and the mass entry in failed_checks. [plot_results.py](plot_results.py)
  uses peak drift ≤ 1e-6; [main.rs](main.rs) prints final drift. These
  agree here but need not agree for a transient deficit.
- In main.rs, measure_sensors scans indices below nlocal(), skips
  is_boundary > 0.5, sums sph.particle_mass and reduces by sum across
  ranks. It does not count unique IDs or integrate the measured density.
  [insert.rs](../../crates/soil_sph_atom/src/insert.rs) supplies the
  lattice rule (floor extent/spacing, minimum one per axis) and
  reference density × spacing³. The replay checks initial counts
  5,500 / 13,770 / 5,500 and allows half a four-decimal kg unit
  (0.00005 kg) for write_csv rounding, not a change to the drift gate.
- setup_recorder records zero. For these constant-step runs, record_step
  samples the first step reaching each 0.005 s target with 1e-12 s slack.
  Replay checks six-decimal times, strict increase, finite fields and
  full coverage. test_invalid_traces checks a valid control and 23
  corrupt variants including bad schema, row width, missing/extra rows,
  reversed, repeated, off-grid and nonfinite times, nonfinite sensor
  values, invalid initial mass and inconsistent mass quanta. A plausible
  whole-quantum edit need not be detectable from row format alone.
- test_synthetic_owner_census uses **synthetic** two-rank records only.
  Expected owners {1,2} and observed {1,1} both give 0.250 kg, but the
  latter has one missing and one excess ID. A missing owner, a ghost
  without an owner and a masked local owner can all give 0.125 kg.
  Counting local IDs before the mask distinguishes masking from missing
  ownership; ghost records are needed to distinguish ghost-only from
  absent. A changed mass can also alter the sum with correct ownership.

## Evidence needed to investigate the mechanism

Repeat with the same revision, inputs, rank layout, runtime versions and
step schedule, plus a matched single-rank control. Establish globally
unique stable fluid tags at insertion. Around the first divergence,
capture synchronized per-rank snapshots every step before and after
exchange and at measurement: tag, owner, local/ghost status, boundary
flag, stored mass, position, velocity and subdomain bounds. Include
send/receive and deletion records, local sums before and after filtering,
and full-precision reduced totals before CSV formatting. Compare owner
multiplicities against the initial roster and reconcile each subtotal
before interpreting any deficit. A separate fine investigation needs
its own logs, backtrace and last consistent snapshots. None of these
mechanisms can be assigned from the saved aggregate series.

## SHA-256 of raw inputs and comparison file

    6efd51f7d084b82d849539230e2e1fb66908f5fe6c83f9a51eda924247f027b1  data/sim_coarse_dx050.csv
    eddb811da9950e2190fb7b44f305ec398846f5bd8cc5818aa7b28b0c73d6d21d  data/sim_medium_dx037.csv
    a5ede6d0bb39bdc27df76e0b6c2e467a3656664b9e198278dfe671415f818c45  data/sim_negctl_zerog.csv
    5e294c32b92ab498dc56f83cffea06b28c255b09d527b05ab781922e76384b6a  config_coarse.toml
    baacfa9f4c79c5e12da6893d333796cfbafe2d038de441ff10fbf8ebdc1121fc  config_medium.toml
    902ea0c904d572883e32244db01dc25ab3631ad354f6fd8b0cc852d373851f2b  config_negctl.toml
    8dde97eccc6e28539331413f8ed202081b8384c449e4e7f7de3ebb488fcf2806  plots/spheric_test2_results.csv
