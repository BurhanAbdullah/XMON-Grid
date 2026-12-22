#!/bin/bash
# Re-runs the frozen v2 case118 protocol (10 sequences per cell, seeds 2026-2030) from the
# corrected reference-angle state. Output goes to reference_angle_repair/raw_npz only.
set -u
REPO=$(cd "$(dirname "$0")/../../../.." && pwd)
OUT="$REPO/results/reviewer_response/reference_angle_repair/raw_npz"
LOG="$OUT/run_log.txt"
mkdir -p "$OUT"
lane() { for s in "$@"; do
  python3 "$REPO/results/reviewer_protocol_v2/scripts/run_v2.py" case118 "$s" "$OUT/case118_$s.npz" 10 >> "$LOG" 2>&1
done; }
lane 2026 2028 2030 &
lane 2027 2029 &
wait
echo "ALL DONE" >> "$LOG"
