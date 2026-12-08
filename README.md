# New muon DIS productions

This folder reconstructs the muon DIS samples produced and filtered by A. Magnan. The layout is the same as in `2026_Muon_Production`: one shared `pipeline/` folder, one `config.sh` per production and a single command, `./prod`.

| Production | FairShip worktree | Branch | Input |
|---|---|---|---|
| `full_SBT_reco` | `FairShip_latest` | `latest` | TRY2026_2018, 261105, `replayfilter` |
| `full_SBT_reco_261112` | `FairShip_latest` | `latest` | TRY2026_2018, 261112, `replayfilter/merged` |
| `unfiltered_reco_test` | `FairShip_pr1540` | `pr1540` | own TRY2026_2018_fullSBT_nDIS100, 261125, one `disreplay_gen` file |
| `unfiltered_reco_onlySBTDIS` | `FairShip_pr1540` | `pr1540` | own TRY2026_2018_fullSBT_nDIS100, 261125, all `disreplay_gen` files |

**Input `full_SBT_reco_261112`:** `/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026_2018/261112/production/replayfilter/merged/replayfilter_merged.root`, the 250 replayfilter files of the 261112 production merged by A. Magnan into one file (5715 events, about 4 % of the 2018 sample). It has the analytical Pythia6 cross section in `muDIS_xsec` (mb, per event) and the fixed muon shield field propagation. `CHUNK=50` in `config.sh` splits the reco into 115 jobs of 50 events (`--firstEvent`/`-n`), output `replayfilter_merged_chunk<first>_rec.root`. The event count comes from `.filter.events_selected` in the `.json`. `reco.sh` reads the input directly from EOS; `prod reco` copies sim and geo once into `$EOS_BASE` for the analysis. `ana` only starts when all chunks exist (or with `--test`).

**Input `full_SBT_reco`:** `/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026_2018/261105/production/replayfilter/*/*/*/muonDis_*_filtered.root`. These are sim files with events that have a two-track vertex with DOCA < 5 cm in the decay volume. No minimum distance to the walls is applied yet. Each folder holds the matching geometry as `geo_<same name>`. There are 190 files with about 40 events each. **Only 97 of them are used:** most folders have two subfolders from two runs of the filter. `INPUT_SELECT` in `config.sh` selects the newer run, recognisable by `filter.path_length_branches` in the `.json` (see "Checking the input"). Reco, `status` and analysis only see these 97 files with 4329 events.

**Input `unfiltered_reco_onlySBTDIS`:** all 622 unfiltered replay files (`disreplay_gen`, no `replayfilter`) of our own production `/eos/experiment/ship/user/jaweiss/newMuonDIS/Production/TRY2026_2018_fullSBT_nDIS100/261125/production/disreplay_gen/*/*/*/sim_*_disreplay_gen.root`, FairShip `pr1540`, `CHUNK=50`. `unfiltered_reco_test` is the runtime test on one of these files (11300 events, fixed `EVENTS=` in its `config.sh`). The replay files come without a `.json`, but `prod` needs the event count per file to split them into chunks. **Before the first `check`/`reco`** (and again whenever new replay files are added), run once:

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
python3 unfiltered_reco_onlySBTDIS/count_events.py
```

It counts the `cbmsim` entries of every file with uproot and writes `sim_X.json` = `{"filter":{"events_selected":N}}` next to `sim_X.root` on EOS. Files that already have a `.json` are skipped. Files it cannot read get no `.json`, so `./prod unfiltered_reco_onlySBTDIS check` reports them.

The reco (`ShipReco.py`) runs with the ACTS track fitter (`--trackFitter acts`) and the calo PID (`geometry/caloScoringPlane_pid_provided.yaml`). There is one job per input file, or with `CHUNK` one job per `CHUNK` events.

## Commands

```bash
cd /afs/cern.ch/work/j/jaweiss/private/newMuonDIS
P=full_SBT_reco

./prod status                 # overview: ready?, reco x/97, jobs in the queue, last submit
./prod $P check               # all items must be "ok"
./prod $P reco short --dry-run
./prod $P reco short          # test first: 5 files
./prod $P reco full           # then all the others
```

`reco` only submits files that have no `*_rec.root` yet. To retry failed jobs, just run `./prod $P reco full` again. As long as jobs of the production are still in the queue, `reco` aborts.

**Checking the result**

```bash
./prod status                                          # reco 97/97 files
grep -L SUCCESS $P/logs/reco/reco_<cluster>_*.out      # no output = all jobs succeeded
```

## Analysis

```bash
./prod $P ana --dry-run       # shows the 27 jobs (18 partialreco, 9 fullreco variants)
./prod $P ana                 # both channels; or: ./prod $P ana fullreco
```

`ana` writes the reco files of the selected inputs to `logs/ana/filelist_<time>.txt` and passes this list to the script (`--filelist`). It does not start while analysis jobs are running, or while a selected file has no reco yet and reco jobs are still in the queue. Reco jobs for files that are not selected do not block it. If reco files are missing, it prints a warning. The analysis runs with `--cut --PID --dist2iWall 5` (caloPID always), like `MuonBackground/FS_26.10/ana_acts`, as one job per variant: {none, `--cutSBTDIS 500`, `--cutSBTDISiny`} × {no veto, `--SBTVeto 45`, `--SBTVeto 90`}, partialreco each also with `--partial_IP_cut 250` (replaces IP(z) in cut step 8 by IP<250; before 2026-12-01 the option had no effect on the cuts) (list in `logs/ana/variants_<time>.txt`, logs `ana_<channel>_<cluster>_<job>.out`). The results are in `$ANA_OUT/<production>_cut_.../` (`ANA_OUT` from `config.sh`, default `$EOS_BASE/analysis`; `unfiltered_reco_onlySBTDIS` uses `.../261125/production/analysis`), containing `plots.root`, the tables and `plots_*/`.

The script is `analysis/dis-analysis-newmudis.py`, a copy of `MuonBackground/FS_26.10/dis-analysis-git-acts.py`. The cutflow and the tables come from its own copy `analysis/selectionsteps_newmudis.py` (not `MuonBackground/selectionsteps.py`); the other helper modules (`detector_layout`, ...) still come from `MuonBackground`. Compared with the original, these things are changed for the files of the newMuDIS generator:
- **DIS vertex:** start point of the last MCTrack with `mother == 0`, i.e. a DIS daughter. `MCTrack[0]` is the incoming muon and starts further upstream. The first daughters can be soft particles of the muon, whose `fW` equals the muon weight.
- **Weight:** `wDIS · σ · 1e-27 · N_A · SUMW_TOT / SUMW_SAMPLES · n_Spill` (normalisation from A. Magnan). Here `wDIS` is the `fW` of the DIS daughters (= w_mu · ρ · L / N_DIS) taken directly from the file, without recomputing `helium_rhoL`. σ is `muDIS_xsec` of the event (analytical, since 261112); where it is −1 (261105, unfiltered disreplay_gen) it is computed with A. Magnan's formula `0.0000599 + 0.0002839 · ln(muDIS_pPythia/2)²` mb (`pPythia` = MC |p| of the incoming muon at its entry into the DIS material, the Pythia beam momentum); only if `muDIS_pPythia` is also invalid the placeholder **0.006 mb** (`SIGMA_DIS_MB`) is used. The log prints how many events used which. `SUMW_TOT = 3.4428233e9` (whole 2018 sample, 1 spill). `SUMW_SAMPLES` is read from the input sim files: the sum of `sum_weights` of all `prepareEvents` records in `muDIS_normalization` (user info of `cbmsim`), as in A. Magnan's `printNormalization.py`. 261105, 97 files: 55814197.2254; 261112 merged: 144877778.97 (250 records). It always sums over all files in the list, so with `--test` the weights are too small. Open questions on the weights: `analysis/OPEN_QUESTIONS.md`.
- **Cutflow** (`selectionsteps_newmudis.py`, selection of A. Magnan, aligned with the neutrino IS selection): DIS in region → has reco candidate → both tracks nDoF>25, χ²/ndf<5, p>1 GeV → both tracks with a TD hit → DOCA<1 cm → fiducial (wall >5 cm, entrance >20 cm, hits in all 4 straw stations) → IP<250 cm → IP<10 cm (semileptonic) or IP<IP(z) (dileptonic) → exactly 1 reco candidate → PID → SBT extrapolation veto (→ mass > 0.15 GeV with `--mass_cut`). Up to the IP cuts, an event passes a cut if any of its candidates passes it and all cuts before it; "exactly 1" then needs `len(Particles) == 1` with that candidate having passed everything. No backfill (`_bf` rows) any more. The efficiency tables (EffPID, EffCuts), the mumu origin counts and `--TestVetos` are removed for now and have to be rebuilt for this cutflow.
- **Tables:** `Sel.txt`/`SelRaw.txt` (weighted/unweighted) per geometry region of the truth DIS vertex, and `SelMat.txt`/`SelRawMat.txt` with the same steps per generator material label `muDIS_material` (MS, UBT, SBTsens, SBTfr, SSTsens, SSTfr, HE, AIR, HeBalloon, REST), for the cross-check with A. Magnan's truth numbers. DIS events in none of our regions are in neither table; their number per material is noted below the material tables.
- **Position plots** (`plots_*/<region>_pos.png`): they come from `MuonBackground/detector_layout.py`, not from `MuonBackground/dis_surviving_xyzplots.py`. There the decay volume is drawn fixed at z = −2500…2500 cm (old geometry), and the z axis ends at 3800 cm. `detector_layout.py` reads target, MHS, MS1–MS7, UBT, decay volume with SBT, T1–T4, magnet, TD and calo plane from the geo file. An SND is only drawn if the geometry contains one. In addition, the results folder contains `detector_layout.txt`: z start, z end, length and x/y extent of each component, read from the geo file. To look at the geometry only: `python3 ../MuonBackground/detector_layout.py <geo file> layout.png`.
- **Input:** searches recursively for `*_rec.root`. The sim file (`X.root`) and the geometry (`geo_X.root`) must be in the same folder. Chunks `X_chunk<first>_rec.root` belong to `X.root` and are attached as a `TChain` in the order of `<first>`; the script stops on a gap or if the reco and sim event counts differ (with `--test` it takes the chunks from event 0 up to the first gap).

### Split analysis (`ANA_PARTS`)

With `ANA_PARTS=N` in `config.sh` (now only `full_SBTss`, N=10: one job would run 7–10 days) `ana` submits a DAG (`logs/ana/ana_<time>.dag`): each variant runs as N jobs `--nparts N --part i` (flavour testmatch), each on every i-th sim file of the full list (`SUMW_SAMPLES` from all files, so the weights are those of the full sample). A part writes its tables, `plots.root` and `state.pkl` (the raw counts, xyz points, ...) to `<result folder>/parts/<i>/`. When all parts of a variant are done, a merge job (`--nparts N --merge`) adds them up and writes the usual results to the result folder. Logs `ana_<channel>_<time>_<variant>[_merge]_<i>.out`. A failed part stops only its merge; `condor_submit_dag` of the rescue DAG (`ana_<time>.dag.rescue001`) runs the rest. With `--test` there is no split.

### Merging the analysed files

`analysis/merge_reco.sh` merges the files of one analysis file list into a single sim/reco/geo triple, e.g. for sharing:

```bash
analysis/merge_reco.sh full_SBT_reco                        # newest logs/ana/filelist_*.txt -> $EOS_BASE/merged/
analysis/merge_reco.sh full_SBT_reco <filelist> <outdir>
```

It writes `muonDis_merged.root` (cbmsim), `muonDis_merged_rec.root` (ship_reco_sim), `geo_muonDis_merged.root` (copy of the first geo file; all 97 are identical) and `filelist.txt`. Sim and reco files are merged in the same order and the script checks that both trees have the same number of entries, because the reco tree is attached as a friend by entry number. Metadata that cannot be summed (`replayFilter`, `FileHeader`, ...) is kept as one ROOT cycle per input file; `replay_sources/<n>/` of all files ends up in one folder and should not be used. For `full_SBT_reco`: 4329 entries in `/eos/user/j/jaweiss/newMuonDIS/full_SBT_reco/merged/`.

### Checking the input

`analysis/check_inputs.py` reads the filtered input files with uproot, without FairShip. It compares the two subfolders that exist for almost every folder and lists overfull events:

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
python3 analysis/check_inputs.py --out full_SBT_reco/input_check
```

It writes `files.csv`, `pairs.csv` and `busy_events.csv`. For `full_SBT_reco` (as of 2026-11-20): 93 of 97 folders have two subfolders with the same `master` file and the same sources. 38 pairs contain exactly the same events, the other 55 overlap by 87–99 %. **Of 8323 events, only 4287 are distinct.** So the analysis would count about twice if it took both subfolders.

**What `check` tests (also runs before every submit):**
- The worktree is on the right branch and has no uncommitted changes (`pixi.lock` is ignored).
- The calo PID is present.
- ACTS is present (`build/lib/libShipActsTracking.so`).
- No C++ source is newer than the build. Otherwise run `pixi cvmfs build` first.
- The input files are readable.

## Where things are

```
newMuonDIS/
├── prod                  the only command you need
├── analysis/
│   ├── dis-analysis-newmudis.py   DIS analysis for newMuDIS files
│   ├── selectionsteps_newmudis.py cutflow steps and tables (own copy of MuonBackground/selectionsteps.py)
│   ├── merge_reco.sh              merge the analysed sim/reco files into one triple
│   ├── check_inputs.py            compare the two filter runs of the input
│   └── OPEN_QUESTIONS.md          open questions on weights and counting
├── pipeline/
│   ├── reco.sh/.sub      reco of one input file (ACTS + calo PID)
│   └── ana.sh/.sub       analysis of one production, one job per channel and variant
└── <production>/
    ├── config.sh         FairShip worktree, branch, input, output folder
    ├── submissions.log   which cluster ran with which commit
    └── logs/reco/, logs/ana/   Condor logs and the job lists (joblist_<time>.txt)

/eos/user/j/jaweiss/newMuonDIS/<production>/
├── <hash>/<hash>/<n>/    same folder structure as the input
│   ├── muonDis_..._filtered_rec.root
│   ├── muonDis_..._filtered_reco.log
│   └── muonDis_..._filtered.root, geo_muonDis_..._filtered.root   (sim + geo, copied by hand)
├── analysis/<production>_cut_.../   results of ./prod ana (plots.root, Sel*.txt, plots_*/)
└── merged/               output of analysis/merge_reco.sh
```

`reco.sh` does **not** copy sim and geo along; both were copied once by hand from the input. The analysis needs them next to the `_rec.root`.

## Adding a new production

Create a folder with a `config.sh`:

```bash
FAIRSHIP=/afs/cern.ch/work/j/jaweiss/FairShip_latest
BRANCH=latest
INPUT_BASE=/eos/experiment/ship/user/ammagnan/MuonDIS/...
INPUT_PATTERN='*/*/*/muonDis_*_filtered.root'
INPUT_SELECT='.filter.path_length_branches'   # optional: jq filter on the .json, empty = all files
EOS_BASE=/eos/user/j/jaweiss/newMuonDIS/<production>
```
