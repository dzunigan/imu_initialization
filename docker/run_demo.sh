#!/bin/bash
# Runs the paper's EuRoC experiments with the bundled data and summarises them (see Dockerfile header).
set -u
ROOT=/imu_init
OUT=${OUT:-/out}
EXPERIMENTS=${EXPERIMENTS:-"exp02 exp01 exp01c"}
SEQUENCES=${SEQUENCES:-"V1_01_easy V1_02_medium V1_03_difficult V2_01_easy V2_02_medium V2_03_difficult MH_01_easy MH_02_easy MH_03_medium MH_04_difficult MH_05_difficult"}
export EXPERIMENTS SEQUENCES
mkdir -p "$OUT/logs"
status=0
for e in $EXPERIMENTS; do
  case $e in
    exp01)  bin=experiment01;  args="" ;;
    exp01c) bin=experiment01c; args="" ;;
    exp02)  bin=experiment02;  args="--nframes=20" ;;   # as in scripts/experiment02.sh
    *) echo "[demo] unknown experiment $e"; exit 2 ;;
  esac
  # the binaries write their CSVs into the cwd; exp01 and exp01c use the same file names -> one dir each
  mkdir -p "$OUT/$e" && cd "$OUT/$e"
  for s in $SEQUENCES; do
    t0=$(date +%s%N)
    if ! "$ROOT/build/$bin" $args --logs_dir="$OUT/logs" --stderrthreshold=2 "$ROOT/data/$s" > "$OUT/logs/${e}_$s.out" 2>&1; then
      echo "[demo] $bin $s FAILED"; tail -5 "$OUT/logs/${e}_$s.out"; status=1
    else
      printf "[demo] %-14s %-16s done in %8.3f s\n" "$bin" "$s" "$(( ($(date +%s%N) - t0) / 1000000 ))e-3"
    fi
  done
done
echo "[demo] host load: $(cat /proc/loadavg)"
python3 -u "$ROOT/docker/summarize.py" "$OUT" "$ROOT/reference" | tee "$OUT/summary.txt"
[ ${PIPESTATUS[0]} -eq 0 ] || status=1
if [ $status -eq 0 ]; then echo "[demo] RESULT: PASS"; else echo "[demo] RESULT: FAIL"; fi
exit $status
