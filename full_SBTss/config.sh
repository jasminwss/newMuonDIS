FAIRSHIP=/afs/cern.ch/work/j/jaweiss/FairShip_pr1540
BRANCH=pr1540
INPUT_BASE=/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026_2018_SBTss/261123/production/disreplay_gen
INPUT_PATTERN='*/*/*/sim_*_disreplay_gen.root'
# master with a failed subjob (evt20_25 missing): left out, so the normalization only counts the 595 complete masters (agreed with A. Magnan)
INPUT_EXCLUDE='/ca5f44c6814dba90934d/'
# reco in our own ship space, not in Magnan's folder (no delete rights there); sim/geo are symlinked next to it
EOS_BASE=/eos/experiment/ship/user/jaweiss/newMuonDIS/Production/TRY2026_2018_SBTss/production/reco
# event count per file from .filter.events_selected in sim_*.json, written once by count_events.py (see README)
CHUNK=5000
# jobs of ~5-6 h start rarely, so more at once do not overload the AFS FairShip workspace (default 200)
MAX_MATERIALIZE=1000
# analysis results next to disreplay_gen instead of inside it (default: $EOS_BASE/analysis)
ANA_OUT=/eos/experiment/ship/user/jaweiss/newMuonDIS/Production/TRY2026_2018_SBTss/production/analysis
# SBT = steel support only (no LiSc): analysis with --steel, variants without SBT veto and cutSBTDISiny
STEEL=1
# analysis split: every variant in ANA_PARTS jobs (testmatch), then a merge job per variant, as one DAG (one job ~7-10 days)
ANA_PARTS=10
