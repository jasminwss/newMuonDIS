# TRY2026_2018_fullSBT_nDIS100 (261125), all unfiltered replay files (disreplay_gen, no replayfilter)
# Same FairShip as full_SBT_reco_261112 (pr1540)
FAIRSHIP=/afs/cern.ch/work/j/jaweiss/FairShip_pr1540
BRANCH=pr1540
INPUT_BASE=/eos/experiment/ship/user/jaweiss/newMuonDIS/Production/TRY2026_2018_fullSBT_nDIS100/261125/production/disreplay_gen
INPUT_PATTERN='*/*/*/sim_*_disreplay_gen.root'
EOS_BASE=$INPUT_BASE
# event count per file from .filter.events_selected in sim_*.json, written once by count_events.py (see README)
CHUNK=1000
# analysis results next to disreplay_gen instead of inside it (default: $EOS_BASE/analysis)
ANA_OUT=/eos/experiment/ship/user/jaweiss/newMuonDIS/Production/TRY2026_2018_fullSBT_nDIS100/261125/production/analysis
