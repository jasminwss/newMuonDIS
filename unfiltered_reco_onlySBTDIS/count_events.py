#!/usr/bin/env python3
"""Write X.json = {"filter": {"events_selected": N}} for every unfiltered replay file X.root.

N = cbmsim entries. ./prod reads .filter.events_selected to split the reco into CHUNK jobs,
replay files (disreplay_gen) come without a .json. Existing .json files are left alone.
The .json goes to OUT_BASE with the same subfolders as below INPUT_BASE (default: next to X.root);
./prod looks next to the input first, then in $EOS_BASE.

    source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
    python3 unfiltered_reco_onlySBTDIS/count_events.py [INPUT_BASE [OUT_BASE]]
"""
import glob
import json
import os
import sys

import uproot

BASE = sys.argv[1] if len(sys.argv) > 1 else "/eos/experiment/ship/user/jaweiss/newMuonDIS/Production/TRY2026_2018_fullSBT_nDIS100/261125/production/disreplay_gen"
BASE = BASE.rstrip("/")
OUT = (sys.argv[2] if len(sys.argv) > 2 else BASE).rstrip("/")
files = sorted(glob.glob(f"{BASE}/*/*/*/sim_*_disreplay_gen.root"))
print(f"{len(files)} replay files, .json to {OUT}")

written = skipped = failed = total = 0
for f in files:
    out = OUT + f[len(BASE) : -len(".root")] + ".json"
    if os.path.exists(out) or os.path.exists(f[: -len(".root")] + ".json"):
        skipped += 1
        continue
    try:
        with uproot.open(f) as r:
            n = r["cbmsim"].num_entries
    except Exception as e:  # broken/incomplete file: no .json, so ./prod check reports it
        print(f"ERROR {f}: {e}", file=sys.stderr)
        failed += 1
        continue
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as fp:
        json.dump({"filter": {"events_selected": n}}, fp)
    written += 1
    total += n
    if written % 100 == 0:
        print(f"... {written} written", flush=True)

print(f"written {written} (events {total}), already there {skipped}, failed {failed}")
sys.exit(1 if failed else 0)
