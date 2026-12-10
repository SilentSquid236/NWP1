#!/bin/bash
# Test V4c (src/voronoi/v4c_predictions.txt, md5 67b9c9af): the Voronoi core
# on the 8 cycles test P90 already copied and forecast with production
# (scratch/p90/runs, scratch/p90/tref), scored against that production arm.
#
#   cd /data5/pierce/AINWP && git pull --ff-only
#   mkdir -p scratch/v4c && cp src/voronoi/v4c_job.sh scratch/v4c/
#   cd scratch/v4c && nohup nice -n 19 bash v4c_job.sh > v4c_job.log 2>&1 &
#
# Writes only under scratch/v4c: one dump per cycle (forecast.py --dump-init,
# no integration), one Voronoi forecast and its verification per cycle, and
# the paired score. Like P90, each forecast waits until no production job is
# running and the next :45 cycle is more than 40 min away.
set -u
ROOT=/data5/pierce/AINWP
HERE="$(cd "$(dirname "$0")" && pwd)"
P90="$ROOT/scratch/p90"
MESH="$ROOT/src/voronoi/meshes/ontario_6_24km_v4b.npz"
THREADS=6
PY=python

busy() {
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

[ -f "$MESH" ] || { echo "no mesh $MESH (pull the commit with src/voronoi)"; exit 1; }
[ -d "$P90/runs" ] || { echo "no $P90/runs (test P90's copies)"; exit 1; }
echo "V4c job $(date -u +%FT%TZ)"
for rd in "$P90"/runs/obs_*; do
    stamp=$(basename "$rd"); stamp=${stamp#obs_}
    rt="${stamp:0:4}-${stamp:4:2}-${stamp:6:2}T${stamp:9:2}"
    mkdir -p "$HERE/dump" "$HERE/voronoi/$stamp"
    dump="$HERE/dump/$stamp.npz"
    if [ ! -f "$dump" ]; then
        $PY -u "$ROOT/src/forecast.py" --run-dir "$rd" --hours 24 --output-every 1 \
            --init-balance exact-free --dump-init "$dump" > "$HERE/dump/$stamp.log" 2>&1
        echo "== $stamp dump rc=$?"
    fi
    out="$HERE/voronoi/$stamp/forecast.npz"
    if [ ! -f "$out" ]; then
        wait_fit
        echo "== $stamp voronoi  $(date -u +%FT%TZ)"
        OMP_NUM_THREADS=$THREADS $PY -u "$ROOT/src/voronoi/run_v4c.py" "$MESH" "$dump" "$out" \
            --hours 24 --threads $THREADS > "$HERE/voronoi/$stamp/run.log" 2>&1
        echo "   run rc=$?  $(tail -n 1 "$HERE/voronoi/$stamp/run.log")"
        $PY -u "$ROOT/src/verify.py" --forecast "$out" --run-time "$rt" \
            --archive "$HERE/voronoi/verification" > "$HERE/voronoi/$stamp/verify.log" 2>&1
        echo "   verify rc=$?"
    fi
done
$PY -u "$ROOT/src/voronoi/v4c_score.py" "$P90/tref/verification" "$HERE/voronoi/verification" \
    --json "$HERE/v4c_score.json"
grep -h '"C1"' "$HERE"/voronoi/*/run.log | cut -c1-400
echo "V4c job done $(date -u +%FT%TZ)"
