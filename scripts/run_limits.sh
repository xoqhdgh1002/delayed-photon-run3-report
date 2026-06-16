#!/bin/bash
# AsymptoticLimits --run blind over model-independent + GMSB cards.
#   modelindep_bin<i> -> 95% CL UL on N_BSM events in SR bin i (-> sigma_vis UL)
#   <point>_gmsb      -> GMSB (Lambda,ctau) expected limit
# Delete results/limits_* before a fresh rescan (stale-json gotcha).
set -u
BASE=/u/user/taebh/DelayedPhotonRun3
COMBINE=/u/user/taebh/Analysis/EXO_24_023/combine_review/impact_N_signal_injection_test/CMSSW_14_1_0_pre4/src
NPAR=${1:-8}
export PYTHONNOUSERSITE=1
source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1
cd "$COMBINE"; eval "$(scramv1 runtime -sh)" 2>/dev/null
cd "$BASE"
OUT=$BASE/results/limits; mkdir -p "$OUT"

run_one() {
  card="$1"; OUT="$2"
  pt=$(basename "$card" .txt)
  json="$OUT/$pt.json"
  [ -s "$json" ] && return 0
  log=$(combine -M AsymptoticLimits --run blind "$card" -n "_$pt" --rAbsAcc 0.0005 2>/dev/null)
  python3 - "$log" "$json" <<'PY'
import sys, re, json
log, out = sys.argv[1], sys.argv[2]
q={}
for lab in ("2.5","16.0","50.0","84.0","97.5"):
    m=re.search(rf"Expected\s*{re.escape(lab)}%:\s*r\s*<\s*([0-9.eE+-]+)", log)
    if m: q[lab]=float(m.group(1))
if "50.0" in q:
    json.dump(q, open(out,"w")); print("ok", out.split('/')[-1], q["50.0"])
else: print("FAIL", out.split('/')[-1])
PY
  rm -f higgsCombine__$pt.AsymptoticLimits.mH*.root higgsCombine_$pt.AsymptoticLimits.mH*.root 2>/dev/null
}
export -f run_one

n=0
for c in $BASE/cards/modelindep_bin*.txt $BASE/cards/*_gmsb.txt; do
  ( run_one "$c" "$OUT" ) &
  n=$((n+1)); (( n % NPAR == 0 )) && wait
done
wait
echo "=== done: $(ls $OUT/*.json 2>/dev/null | wc -l) limit jsons in $OUT ==="
