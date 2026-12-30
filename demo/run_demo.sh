#!/usr/bin/env bash
# Run the pediatric workflow end to end on synthetic data.
#
#   bash demo/run_demo.sh             Python stages only
#   bash demo/run_demo.sh --with-r    also ComBat, Firth, gPCA and PERMANOVA (needs R)
#
# The analysis scripts read data/raw/ relative to their own location, so they are
# copied into a separate workspace. Your real data/ and results/ are never touched.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK="$REPO/demo/workspace"
WITH_R=0
case "${1:-}" in
  "") ;;
  --with-r) WITH_R=1 ;;
  *) echo "Usage: bash demo/run_demo.sh [--with-r]" >&2; exit 2 ;;
esac

rm -rf "$WORK"
mkdir -p "$WORK/logs"
cp -R "$REPO/scripts" "$WORK/scripts"
cd "$WORK"

PY="${PYTHON:-python}"
OUT="results/demo"
S="scripts/pediatric"

step() {   # step <log name> <command...>
  local name="$1"; shift
  printf '  %-34s' "$name"
  if "$@" > "logs/$name.log" 2>&1; then echo "ok"
  else echo "FAILED"; tail -20 "logs/$name.log" >&2; exit 1; fi
}

echo "Demo on SYNTHETIC data (workspace: demo/workspace)"
step 00_synthetic_data   "$PY" "$REPO/demo/make_synthetic_data.py" --outdir data/raw
step 01_cohort_qc        "$PY" $S/01_cohort_qc.py --outdir $OUT
step 02_associations     "$PY" $S/02_protein_associations.py \
                           --stage primary fgf21 permutation sex --outdir $OUT
step 03_crosscenter_raw  "$PY" $S/03_crosscenter_analysis.py --stage raw_crosscenter --outdir $OUT
if [[ $WITH_R == 1 ]]; then
  step 03_combat         "$PY" $S/03_crosscenter_analysis.py --stage combat --outdir $OUT
  step 03_combat_models  "$PY" $S/03_crosscenter_analysis.py \
                           --stage combat_regression acc_misc gpca permanova \
                           --gpca_nperm 200 --permanova_nperm 999 --outdir $OUT --results_dir $OUT
  step 02_firth          "$PY" $S/02_protein_associations.py --stage firth \
                           --outdir $OUT --results_dir $OUT
fi
step 04_discrimination   "$PY" $S/04_discrimination.py --outdir $OUT/auc \
                           --n-repeats 10 --n-repeats-perm 2 --n-perm 50 --n-bootstrap 500

"$PY" "$REPO/demo/check_demo.py" "$WORK/$OUT" $([[ $WITH_R == 1 ]] && echo --with-r)
