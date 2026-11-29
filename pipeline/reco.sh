#!/bin/bash
set -eo pipefail

# Reconstruction (ACTS + calo PID) of one filtered muon DIS file, or of one chunk of events of it.
# Arguments (see reco.sub, filled in by ../prod via the job list):
#   $1 = FAIRSHIP  FairShip worktree of this production
#   $2 = INPUT     sim file, the geo file geo_<same name> lies next to it
#   $3 = REC_FILE  reco output on EOS (X_rec.root, or X_chunk<first>_rec.root for a chunk)
#   $4 = FIRST     first event of the chunk
#   $5 = NEVENTS   events in the chunk, 0 = the whole file
# If REC_FILE already exists the job does nothing, so resubmitting only redoes what is missing.

FAIRSHIP=$1
INPUT=$2
REC_FILE=$3
FIRST=${4:-0}
NEVENTS=${5:-0}

NAME=$(basename "$INPUT")
GEO="$(dirname "$INPUT")/geo_${NAME#sim_}"   # replay outputs: sim_X.root comes with geo_X.root
REC_NAME="${NAME%.root}_rec.root"   # name ShipReco.py gives its output (in the working dir)
OUTDIR=$(dirname "$REC_FILE")
RANGE=()
# ship_reco_sim of a chunk starts at entry 0 = sim entry FIRST; the analysis chains the chunks in order
[ "$NEVENTS" -gt 0 ] && RANGE=(--firstEvent "$FIRST" -n "$NEVENTS")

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
echo "Input: $INPUT${RANGE[*]:+, events $FIRST..$((FIRST + NEVENTS - 1))}"

WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT
cd "$WORKDIR"

# the input is opened read-only and ShipReco.py writes into the working dir: no local copy needed
# (a 634 MB merged file would otherwise be copied by every chunk job)
echo
echo "Reconstruction using ShipReco.py (ACTS, calo PID)"
echo "=============================================================="
"${PIXI_RUN[@]}" python "$FAIRSHIP/macro/ShipReco.py" \
    -f "$INPUT" \
    -g "$GEO" \
    "${RANGE[@]}" \
    --trackFitter acts \
    --caloScoringPlanePID "$FAIRSHIP/geometry/caloScoringPlane_pid_provided.yaml" 2>&1 | tee reco.log

[ -s "$REC_NAME" ] || { echo "ERROR: reco output not produced"; ls -lh "$WORKDIR"; exit 1; }

# copy under a temporary name first, so an interrupted copy is never counted as done
cp "$REC_NAME" "$REC_FILE.part"
mv "$REC_FILE.part" "$REC_FILE"
cp reco.log "${REC_FILE%_rec.root}_reco.log"

echo "SUCCESS: $REC_FILE"
