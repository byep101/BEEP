#!/usr/bin/env bash
# Linux/WSL. Usage: bash replay_mpad.sh BEEP_ROOT PLMC_BINARY NEW_OUTPUT_DIR
set -euo pipefail
if [ "$#" -ne 3 ]; then
  echo "Usage: bash replay_mpad.sh BEEP_ROOT PLMC_BINARY NEW_OUTPUT_DIR" >&2
  exit 2
fi
repo=$(cd "$1" && pwd -P)
binary=$(realpath "$2")
freeze="$repo/mpade_mpad_project/coevolution/round1_freeze_20261204"
ros="$repo/rosc_project"
test -x "$binary"
test -f "$freeze/score_background.py"
test -f "$ros/coevolution/round1_scoring_freeze_20261127/scripts/04_compare.py"
python3 -c 'import Bio, numpy, pandas, scipy'
(cd "$freeze" && sha256sum --quiet -c SHA256SUMS)
# Refuse to replace an existing work directory. The scoring code uses a fixed
# relative path to the shared RosC scripts, so mirror the directory depth.
mkdir "$3"
out=$(cd "$3" && pwd -P)
run="$out/mpade_mpad_project/coevolution/replay"
mkdir -p "$run"
ln -s "$ros" "$out/rosc_project"
ln -s "$freeze/fungal_p450_background" "$freeze/reviewed_union" "$run/"
cp "$freeze/score_background.py" "$run/"
echo "Scoring directory: $run/background_scores"
sha256sum "$binary"
python3 "$run/score_background.py" prepare
python3 "$run/score_background.py" mip
python3 "$run/score_background.py" dca --plmc "$binary"
python3 "$run/score_background.py" compare
cat "$run/background_scores/comparison/comparison_summary.txt"
