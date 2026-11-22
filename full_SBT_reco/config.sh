# Reco of the filtered muon DIS sample TRY2026_2018 (A. Magnan, 261105): two-track vertices, DOCA < 5 cm,
# inside the decay vessel, no wall clearance yet. Full SBT geometry (from the geo files of the input).
FAIRSHIP=/afs/cern.ch/work/j/jaweiss/FairShip_latest
BRANCH=latest
INPUT_BASE=/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026_2018/261105/production/replayfilter
INPUT_PATTERN='*/*/*/muonDis_*_filtered.root'
# only the newer filter run: most folders have two subfolders with the same events, the older run (7.11.)
# has no path_length_branches in its .json, the newer one (8.11.) has (see README, "Eingabe prüfen")
INPUT_SELECT='.filter.path_length_branches'
EOS_BASE=/eos/user/j/jaweiss/newMuonDIS/full_SBT_reco
