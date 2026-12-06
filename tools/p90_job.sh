#!/bin/bash
# Test P90, part 2 (prediction Q8; src/dynamics/p90_predictions.txt, md5 b1f4e781).
# Dry 12 km 24 h forecasts from the same archived analyses with the two forms
# of the theta diffusion, each verified against ASOS into its own archive.
#
#   cd /data5/pierce/AINWP && git pull          # needs the commit with --theta-diffusion
#   mkdir -p scratch/p90 && cp tools/p90_job.sh tools/p90_compare.py scratch/p90/
#   cd scratch/p90 && nohup nice -n 19 bash p90_job.sh 8 > p90_job.log 2>&1 &
#
# Argument: how many of the most recent complete cycles to use (default 8).
# Nothing in data/ is written: each run directory is copied (analysis files
# only) into scratch/p90/runs/ first, and verify.py writes to scratch/p90/<arm>/.
# Like test L1, each forecast waits until no cron job is running and the next
# :45 production cycle is more than 40 min away.
set -u
N="${1:-8}"
ROOT=/data5/pierce/AINWP
DATA="${NWP_DATA_ROOT:-$ROOT/data}"
HERE="$(cd "$(dirname "$0")" && pwd)"
THREADS=6
PY=python

busy() {   # a production job is running, or the next :45 start is < 40 min away
    pgrep -f "tools/daily.sh|tools/cam_cycle.sh" > /dev/null && return 0
    local h now day0 next
    now=$(date -u +%s)
    day0=$(date -u -d "$(date -u +%F)" +%s)
    for h in 1 7 13 19 25; do
        next=$(( day0 + h * 3600 + 45 * 60 ))
        if [ "$next" -gt "$now" ]; then
            [ $(( next - now )) -lt 2400 ] && return 0
            return 1
        fi
    done
    return 1
}
wait_fit() { while busy; do sleep 120; done; }

# the N most recent obs_ runs with an analysis that are at least 30 h old
mapfile -t RUNS < <(ls -d "$DATA"/tensors_3d/obs_* 2>/dev/null | sort | while read -r d; do
    [ -f "$d/obs_analysis_f00.npz" ] || continue
    s=$(basename "$d"); s=${s#obs_}                 # 20261201_06
    t=$(date -u -d "${s:0:8} ${s:9:2}:00" +%s) || continue
    [ $(( $(date +%s) - t )) -gt $(( 30 * 3600 )) ] && echo "$d"
done | tail -n "$N")
echo "P90 job $(date -u +%FT%TZ): ${#RUNS[@]} cycles"

for src in "${RUNS[@]}"; do
    stamp=$(basename "$src"); stamp=${stamp#obs_}
    rt="${stamp:0:4}-${stamp:4:2}-${stamp:6:2}T${stamp:9:2}"
    rd="$HERE/runs/obs_$stamp"
    if [ ! -d "$rd" ]; then
        mkdir -p "$rd"
        find "$src" -maxdepth 1 -type f ! -name 'forecast*' -exec cp -p {} "$rd"/ \;
    fi
    for arm in level_mean tref; do
        out="$HERE/$arm/$stamp/forecast.npz"
        [ -f "$out" ] && continue
        mkdir -p "$(dirname "$out")"
        wait_fit
        echo "== $stamp $arm  $(date -u +%FT%TZ)"
        OMP_NUM_THREADS=$THREADS $PY -u "$ROOT/src/forecast.py" --run-dir "$rd" --hours 24 \
            --output-every 1 --backend torch --threads $THREADS --init-balance exact-free \
            --theta-diffusion "$arm" --out "$out" > "$HERE/$arm/$stamp/forecast.log" 2>&1
        echo "   forecast rc=$?"
        $PY -u "$ROOT/src/verify.py" --forecast "$out" --run-time "$rt" \
            --archive "$HERE/$arm/verification" > "$HERE/$arm/$stamp/verify.log" 2>&1
        echo "   verify rc=$?"
    done
done

for arm in level_mean tref; do
    echo "== summary $arm"
    $PY -u "$ROOT/src/verify.py" --forecast none --summary --archive "$HERE/$arm/verification"
done
$PY -u "$HERE/p90_compare.py" "$HERE"
echo "P90 job done $(date -u +%FT%TZ)"
