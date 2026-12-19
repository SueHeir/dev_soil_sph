#!/usr/bin/env bash
# Usage: run_capped.sh <config> <out_dir> <ranks> <max_secs>
# Builds the driver (mpi_backend) and runs it under a wall-clock cap. The full
# stdout (including every HIST sample) lands in <out_dir>/run.log.
set -u
cfg=$1; out=$2; np=$3; cap=$4
mkdir -p "$out"
cargo build --release --features mpi_backend --example bench_cylinder_re100 || exit 2
echo "host=${MAC_RUN_HOST:-$(hostname)} arch=$(uname -m)-$(uname -s) cap=${cap}s" > "$out/run.log"
mpirun --oversubscribe -np "$np" target/release/examples/bench_cylinder_re100 "$cfg" >> "$out/run.log" 2>&1 &
pid=$!
( sleep "$cap"; echo "WALL-CLOCK CAP ${cap}s REACHED" >> "$out/run.log"; kill "$pid" 2>/dev/null ) &
wd=$!
wait "$pid"; rc=$?
kill "$wd" 2>/dev/null
echo "driver_exit=$rc" >> "$out/run.log"
tail -40 "$out/run.log"
exit $rc
