# Reco of the filtered muon DIS sample TRY2026_2018 (A. Magnan, 261112): 250 replayfilter files merged into one
# (5715 events, ~4 % of the 2018 sample), analytical Pythia6 cross section in muDIS_xsec, fixed muon shield field.
# Full SBT geometry (geo_replayfilter_merged.root next to the input).
FAIRSHIP=/afs/cern.ch/work/j/jaweiss/FairShip_latest
BRANCH=latest
INPUT_BASE=/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026_2018/261112/production/replayfilter/merged
INPUT_PATTERN='replayfilter_merged.root'
EOS_BASE=/eos/user/j/jaweiss/newMuonDIS/full_SBT_reco_261112
# one reco job per 50 events (115 jobs); event count from .filter.events_selected of the .json
CHUNK=50
