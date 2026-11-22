#!/bin/bash
# Merge the files of one analysis file list into a single sim/reco/geo triple that dis-analysis-newmudis.py can read.
#   analysis/merge_reco.sh <production> [filelist] [outdir]
#     filelist  *_rec.root files, one per line (default: newest <production>/logs/ana/filelist_*.txt, i.e. what ./prod ana used)
#     outdir    default: $EOS_BASE/merged
# Output: muonDis_merged.root (cbmsim), muonDis_merged_rec.root (ship_reco_sim), geo_muonDis_merged.root, filelist.txt.
# Sim and reco files are merged in the same order, so entry i of both trees stays the same event (friend trees).
# Analyse with: echo <outdir>/muonDis_merged_rec.root > list.txt; python dis-analysis-newmudis.py --filelist list.txt ...
set -euo pipefail

ROOT_DIR=$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/.." && pwd)
die() { echo "ERROR: $*" >&2; exit 1; }

[ $# -ge 1 ] || { sed -n '2,8p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 1; }
PROD_DIR=$ROOT_DIR/$1
[ -f "$PROD_DIR/config.sh" ] || die "unknown production '$1'"
# shellcheck source=/dev/null
source "$PROD_DIR/config.sh"

FILELIST=${2:-$(ls -t "$PROD_DIR"/logs/ana/filelist_*.txt 2> /dev/null | head -1)}
OUTDIR=${3:-$EOS_BASE/merged}
[ -s "$FILELIST" ] || die "file list missing or empty: $FILELIST"

mapfile -t recs < <(grep -v '^#' "$FILELIST" | sed '/^\s*$/d')
sims=()
for r in "${recs[@]}"; do
    s=${r%_rec.root}.root
    [ -f "$r" ] || die "reco file missing: $r"
    [ -f "$s" ] || die "sim file missing: $s"
    sims+=("$s")
done
geo=$(dirname "${sims[0]}")/geo_$(basename "${sims[0]}")  # all files of a production share one geometry
[ -f "$geo" ] || die "geo file missing: $geo"

echo "Merging ${#recs[@]} files from $FILELIST into $OUTDIR"
mkdir -p "$OUTDIR"
export PATH=/cvmfs/ship-nightlies.cern.ch/pixi/0.72.0-rattlerfs-layers-d5a7568/bin:$PATH
run() { pixi cvmfs "$FAIRSHIP" "$@"; }  # hadd/ROOT of the FairShip env, it knows the ShipMCTrack etc. classes

WORKDIR=$(mktemp -d)
trap 'rm -rf "$WORKDIR"' EXIT
run hadd -f "$WORKDIR/muonDis_merged.root" "${sims[@]}"
run hadd -f "$WORKDIR/muonDis_merged_rec.root" "${recs[@]}"

# friend trees are matched by entry number: both must have the same number of entries
run python -c '
import sys, ROOT
fs, fr = ROOT.TFile.Open(sys.argv[1]), ROOT.TFile.Open(sys.argv[2])  # keep the files open while reading the trees
s, r = fs.Get("cbmsim").GetEntries(), fr.Get("ship_reco_sim").GetEntries()
print(f"cbmsim {s} entries, ship_reco_sim {r} entries")
sys.exit(s != r)' "$WORKDIR/muonDis_merged.root" "$WORKDIR/muonDis_merged_rec.root" \
    || die "entry counts differ, merged files not copied"

cp "$WORKDIR/muonDis_merged.root" "$WORKDIR/muonDis_merged_rec.root" "$OUTDIR/"
cp "$geo" "$OUTDIR/geo_muonDis_merged.root"
cp "$FILELIST" "$OUTDIR/filelist.txt"
echo "SUCCESS: $OUTDIR/muonDis_merged_rec.root (+ sim, geo, filelist.txt)"
