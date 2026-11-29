#!/usr/bin/env python3
"""Write X.json = {"filter": {"events_selected": N}} next to every unfiltered replay file X.root.

N = cbmsim entries. ./prod reads .filter.events_selected to split the reco into CHUNK jobs,
replay files (disreplay_gen) come without a .json. Existing .json files are left alone.

    source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
    python3 unfiltered_reco_onlySBTDIS/count_events.py
"""
import glob
import json
import os
import sys

import uproot

BASE = "/eos/experiment/ship/user/jaweiss/newMuonDIS/Production/TRY2026_2018_fullSBT_nDIS100/261125/production/disreplay_gen"
files = sorted(glob.glob(f"{BASE}/*/*/*/sim_*_disreplay_gen.root"))
print(f"{len(files)} replay files")

written = skipped = failed = total = 0
for f in files:
    out = f[: -len(".root")] + ".json"
    if os.path.exists(out):
        skipped += 1
        continue
    try:
        with uproot.open(f) as r:
            n = r["cbmsim"].num_entries
    except Exception as e:  # broken/incomplete file: no .json, so ./prod check reports it
        print(f"ERROR {f}: {e}", file=sys.stderr)
        failed += 1
        continue
    with open(out, "w") as fp:
        json.dump({"filter": {"events_selected": n}}, fp)
    written += 1
    total += n

print(f"written {written} (events {total}), already there {skipped}, failed {failed}")
sys.exit(1 if failed else 0)
