#!/usr/bin/env bash
# dev_soil_sph validation set — one-command, skeptic-facing runner.
#
# Builds and runs ONLY the validation examples (rest_state, hydrostatic_column,
# column_collapse aspect sweep + a/b/c resolution check + MPI 1/2/4-rank
# invariance, μ(I) return-map recovery, and footpad bearing/sinkage), each of
# which asserts a NUMERIC pass/fail against an external reference (Bui 2008
# tensile stability; Lube 2005 / Lagrée-Staron-Popinet 2011 run-out & deposit
# scalings; Jop-Forterre-Pouliquen 2006 / GDR MiDi 2004 μ(I) constants;
# Bekker/Wong & DIRT DEM plate sinkage). Any FAIL exits non-zero.
#
# The demoted demos (haff_cooling, shear_heating, conduction_test,
# defluidization) are intentionally NOT run here — see validation/manifest.toml.
#
# Usage:  source ~/projects/.build-env && validation/run.sh
set -uo pipefail
cd "$(dirname "$0")/.."   # repo root
if [ -n "${BENCH_PYTHON:-}" ]; then
  PY_CMD=("$BENCH_PYTHON")
elif python3 -c "import matplotlib" >/dev/null 2>&1; then
  PY_CMD=(python3)
elif command -v uv >/dev/null 2>&1; then
  PY_CMD=(uv run --quiet --with matplotlib python3)
else
  PY_CMD=(python3)
fi

pass=0; fail=0
run() { # <name> <config> <extra-run-args...>
  local name="$1" cfg="$2"; shift 2
  echo "── $name  ($cfg) ───────────────────────────────────────────"
  local log; log="$(mktemp)"
  # Run ONCE; the example itself exits non-zero on FAIL (its own numeric checks).
  if cargo run --release --example "$name" -- "$cfg" "$@" >"$log" 2>/dev/null; then
    grep -E "^(PASS|FAIL)" "$log" || echo "  (ran, no PASS line)"
    pass=$((pass+1))
  else
    grep -E "^(PASS|FAIL)" "$log" || echo "  (no result)"
    fail=$((fail+1)); echo "  -> FAILED: $name ($cfg)"
  fi
  rm -f "$log"
}

run_noarg() { # <name>   self-contained example (target constants baked in, no config file)
  local name="$1"
  echo "── $name  (self-contained) ─────────────────────────────────"
  local log; log="$(mktemp)"
  # Exit code is the verdict (0 = PASS); the example prints its own checks.
  if cargo run --release --example "$name" >"$log" 2>/dev/null; then
    grep -E "^(PASS|FAIL|ALL CHECKS|checks:)" "$log" || echo "  (ran, exit 0 = PASS)"
    pass=$((pass+1))
  else
    grep -E "^(PASS|FAIL|CHECKS FAILED)" "$log" || echo "  (no result)"
    fail=$((fail+1)); echo "  -> FAILED: $name"
  fi
  rm -f "$log"
}

run_script() { # <label> <script>
  local label="$1" script="$2"
  echo "── $label  ($script) ─────────────────────────────────"
  local log; log="$(mktemp)"
  if "${PY_CMD[@]}" "$script" >"$log" 2>/dev/null; then
    grep -E "^(PASS|FAIL|===|positive:|zero-g|reference:)" "$log" || echo "  (ran, exit 0 = PASS)"
    pass=$((pass+1))
  else
    grep -E "^(PASS|FAIL|===|positive:|zero-g|reference:|CHECKS FAILED)" "$log" || echo "  (no result)"
    fail=$((fail+1)); echo "  -> FAILED: $label"
  fi
  rm -f "$log"
}

echo "=== dev_sph validation set ==="
run rest_state         examples/rest_state/config.toml
run hydrostatic_column examples/hydrostatic_column/config.toml
# Runs every positive aspect-ratio case plus its deliberately wrong-physics
# control, regenerates the measured-vs-reference graph, and is non-zero if any
# physical case misses its cited band.  It does not recast a miss as a pass.
run_script column_collapse_aspect_sweep examples/column_collapse/sweep.py
# μ(I) return-map recovery: shear a pressurized sample across a range of inertial
# numbers I and fit (μ_s, μ_2, I_0); the example asserts the fit reproduces the
# Jop-Forterre-Pouliquen 2006 glass-bead constants within tolerance (exit != 0 on
# fail). Self-contained, so no config file.
run_noarg simple_shear_mu_i
# This is an independent external Bekker/Wong + DIRT DEM gate, not a demo.
run_script footpad_bearing_sinkage examples/footpad/sweep.py
# MPI 1/2/4-rank domain-decomposition invariance gate for column_collapse (config_a).
run_script column_collapse_mpi_invariance examples/column_collapse/mpi_invariance.py

echo "=========================================="
echo "validation set: $pass passed, $fail failed"
[ "$fail" -eq 0 ] || exit 1
echo "ALL VALIDATIONS PASSED"
