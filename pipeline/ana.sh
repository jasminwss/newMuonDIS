#!/bin/bash
set -eo pipefail

# DIS analysis (analysis/dis-analysis-newmudis.py) of one production, one selection channel.
# Arguments (see ana.sub, filled in by ../prod):
#   $1 = FAIRSHIP  FairShip worktree of this production
#   $2 = SCRIPT    analysis script
#   $3 = FILELIST  text file with the *_rec.root files to analyse, one per line (written by prod)
#   $4 = OUTDIR    results go to <OUTDIR>/<TAG><options>/
#   $5 = TAG       e.g. full_SBT_reco_
#   $6 = CHANNEL   partialreco | fullreco
#   $7 = OPTS      variant options for the script, e.g. '--cutSBTDIS 500 --SBTVeto 45' (may be empty)
#   $8... = EXTRA  optional extra options for the script, e.g. --test (output to <OUTDIR>/test_...),
#                  --nparts N --part i (one part of the files) or --nparts N --merge (add up the parts)

FAIRSHIP=$1
SCRIPT=$2
FILELIST=$(realpath "$3")  # absolute: the script runs in a scratch dir (cd below)
OUTDIR=$4
TAG=$5
CHANNEL=$6
OPTS=${7:-}
EXTRA=("${@:8}")

export QT_QPA_PLATFORM=offscreen
export PATH=/cvmfs/ship-nightlies.cern.ch/pixi/0.72.0-rattlerfs-layers-d5a7568/bin:$PATH
echo "Using FAIRSHIP=$FAIRSHIP (pixi cvmfs), branch $(git -C "$FAIRSHIP" branch --show-current), commit $(git -C "$FAIRSHIP" rev-parse --short HEAD)"
[ -s "$FILELIST" ] || { echo "ERROR: file list missing or empty: $FILELIST"; exit 1; }
echo "channel=$CHANNEL options=${OPTS:-none} input=$FILELIST ($(wc -l < "$FILELIST") files) output=$OUTDIR"

# the script writes plots_<options>/ into the cwd: run in a scratch dir and copy them to OUTDIR afterwards
WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT
cd "$WORKDIR"
mkdir -p "$OUTDIR"

pixi cvmfs "$FAIRSHIP" python "$SCRIPT" \
    --filelist "$FILELIST" --outdir "$OUTDIR" --tag "$TAG" \
    --cut --channel "$CHANNEL" --PID --dist2iWall 5 $OPTS "${EXTRA[@]}"

for d in plots_*/; do
    [ -d "$d" ] && cp -r "$d" "$OUTDIR/"
done
echo "SUCCESS: analysis $CHANNEL ${OPTS} ${EXTRA[*]} -> $OUTDIR"
