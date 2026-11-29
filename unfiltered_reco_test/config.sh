# Runtime test: reco of one UNFILTERED replay file (disreplay_gen, no replayfilter), own production
# TRY2026_2018_fullSBT_nDIS100 (261125), range evt0_20 = 11300 cbmsim entries.
# Same FairShip as full_SBT_reco_261112 (pr1540), so chunk runtimes are comparable with the filtered sample.
FAIRSHIP=/afs/cern.ch/work/j/jaweiss/FairShip_pr1540
BRANCH=pr1540
INPUT_BASE=/eos/experiment/ship/user/jaweiss/newMuonDIS/Production/TRY2026_2018_fullSBT_nDIS100/261125/production/disreplay_gen/0a6eae55c819f3cb7227/61c54386f29a4448b351bc0a0ca59573/0
INPUT_PATTERN='sim_*_disreplay_gen.root'
EOS_BASE=/eos/user/j/jaweiss/newMuonDIS/unfiltered_reco_test
# no .json next to replay files: event count given here (cbmsim entries, checked with ROOT 2026-11-28)
EVENTS=11300
CHUNK=50
