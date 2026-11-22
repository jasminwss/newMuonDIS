#!/bin/bash
set -eo pipefail

# Reconstruction (ACTS + calo PID) of one filtered muon DIS file.
# Arguments (see reco.sub, filled in by ../prod via the job list):
#   $1 = FAIRSHIP  FairShip worktree of this production
#   $2 = INPUT     muonDis_*_filtered.root (sim file), the geo file geo_<same name> lies next to it
#   $3 = OUTDIR    output folder on EOS, mirrors the input folder <hash>/<hash>/<n>/
# If the reco file already exists in OUTDIR the job does nothing, so resubmitting only redoes what is missing.

FAIRSHIP=$1
INPUT=$2
OUTDIR=$3

NAME=$(basename "$INPUT")
GEO="$(dirname "$INPUT")/geo_$NAME"
REC_NAME="${NAME%.root}_rec.root"   # name ShipReco.py gives its output
REC_FILE="$OUTDIR/$REC_NAME"

if [ -f "$REC_FILE" ]; then
    echo "SUCCESS: nothing to do, $REC_FILE exists."
    exit 0
fi
[ -f "$INPUT" ] || { echo "ERROR: input file missing: $INPUT"; exit 1; }
[ -f "$GEO" ]   || { echo "ERROR: geo file missing: $GEO"; exit 1; }

# prod creates OUTDIR before submitting; retry in case EOS has not shown it to this node yet
for attempt in {1..12}; do
    mkdir -p "$OUTDIR" && break
    [ -d "$OUTDIR" ] && break
    sleep $((RANDOM % 20 + 5))
done
[ -d "$OUTDIR" ] || { echo "ERROR: could not create $OUTDIR"; exit 1; }

export QT_QPA_PLATFORM=offscreen
# environment served from CVMFS (pixi cvmfs), the workspace must be given explicitly in a job
export PATH=/cvmfs/ship-nightlies.cern.ch/pixi/0.72.0-rattlerfs-layers-d5a7568/bin:$PATH
PIXI_RUN=(pixi cvmfs "$FAIRSHIP")
echo "Using FAIRSHIP=$FAIRSHIP (pixi cvmfs), branch $(git -C "$FAIRSHIP" branch --show-current), commit $(git -C "$FAIRSHIP" rev-parse --short HEAD)"
echo "Input: $INPUT"

WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT
cd "$WORKDIR"

# local copies: the input folders are someone else's and read-only, ShipReco.py writes next to its working dir
cp "$INPUT" "$NAME"
cp "$GEO" "geo_$NAME"

echo
echo "Reconstruction using ShipReco.py (ACTS, calo PID)"
echo "=============================================================="
"${PIXI_RUN[@]}" python "$FAIRSHIP/macro/ShipReco.py" \
    -f "$NAME" \
    -g "geo_$NAME" \
    --trackFitter acts \
    --caloScoringPlanePID "$FAIRSHIP/geometry/caloScoringPlane_pid_provided.yaml" 2>&1 | tee reco.log

[ -s "$REC_NAME" ] || { echo "ERROR: reco output not produced"; ls -lh "$WORKDIR"; exit 1; }

# copy under a temporary name first, so an interrupted copy is never counted as done
cp "$REC_NAME" "$REC_FILE.part"
mv "$REC_FILE.part" "$REC_FILE"
cp reco.log "$OUTDIR/${NAME%.root}_reco.log"

echo "SUCCESS: $REC_FILE"
