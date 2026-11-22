# Neue Muon-DIS-Produktionen

Hier werden die von A. Magnan erzeugten und gefilterten Muon-DIS-Samples rekonstruiert. Der Aufbau entspricht dem von `2026_Muon_Production`: ein gemeinsamer `pipeline/`-Ordner, eine `config.sh` pro Produktion und ein einziger Befehl, `./prod`.

| Produktion | FairShip-Worktree | Branch | Eingabe |
|---|---|---|---|
| `full_SBT_reco` | `FairShip_latest` | `latest` | TRY2026_2018, 261105, `replayfilter` |

**Eingabe `full_SBT_reco`:** `/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026_2018/261105/production/replayfilter/*/*/*/muonDis_*_filtered.root`. Diese Dateien sind Sim-Dateien mit Ereignissen, die einen Zwei-Spur-Vertex mit DOCA < 5 cm im Zerfallsvolumen haben. Ein Mindestabstand zu den Wänden ist noch nicht angewendet. In jedem Ordner liegt die passende Geometrie als `geo_<gleicher Name>`. Es gibt 190 Dateien mit jeweils etwa 40 Ereignissen. **Verwendet werden nur 97 davon:** Die meisten Ordner haben zwei Unterordner aus zwei Läufen des Filters. `INPUT_SELECT` in `config.sh` wählt den neueren Lauf, erkennbar an `filter.path_length_branches` in der `.json` (siehe „Eingabe prüfen“). Reco, `status` und Analyse sehen nur diese 97 Dateien mit 4329 Events.

Die Reco (`ShipReco.py`) läuft mit dem ACTS-Track-Fitter (`--trackFitter acts`) und der Calo-PID (`geometry/caloScoringPlane_pid_provided.yaml`). Pro Eingabedatei gibt es einen Job.

## Befehle

```bash
cd /afs/cern.ch/work/j/jaweiss/private/newMuonDIS
P=full_SBT_reco

./prod status                 # Überblick: bereit?, reco x/97, Jobs in der Queue, letzter Submit
./prod $P check               # alle Punkte müssen "ok" sein
./prod $P reco short --dry-run
./prod $P reco short          # erst testen: 5 Dateien
./prod $P reco full           # danach alle übrigen
```

`reco` submittet nur Dateien, für die es noch kein `*_rec.root` gibt. Um fehlgeschlagene Jobs zu wiederholen, rufst du `./prod $P reco full` einfach noch einmal auf. Solange noch Jobs der Produktion in der Queue sind, bricht `reco` ab.

**Ergebnis prüfen**

```bash
./prod status                                          # reco 97/97 files
grep -L SUCCESS $P/logs/reco/reco_<cluster>_*.out      # keine Ausgabe = alle Jobs erfolgreich
```

## Analyse

```bash
./prod $P ana --dry-run       # zeigt die zwei Jobs (partialreco, fullreco)
./prod $P ana                 # beide Kanäle; oder: ./prod $P ana fullreco
```

`ana` schreibt die Reco-Dateien der gewählten Eingaben in `logs/ana/filelist_<zeit>.txt` und gibt diese Liste dem Skript (`--filelist`). Es startet nicht, solange Analyse-Jobs laufen oder einer gewählten Datei die Reco fehlt, während noch Reco-Jobs in der Queue sind. Reco-Jobs für nicht gewählte Dateien blockieren nicht. Wenn Reco-Dateien fehlen, gibt es eine Warnung aus. Die Analyse läuft mit `--cut --PID --dist2iWall 5`, wie `MuonBackground/FS_26.10/ana_acts`. Die Ergebnisse liegen in `$EOS_BASE/analysis/<produktion>_cut_.../`, darin `plots.root`, die Tabellen und `plots_*/`.

Das Skript ist `analysis/dis-analysis-newmudis.py`, eine Kopie von `MuonBackground/FS_26.10/dis-analysis-git-acts.py`. Die Hilfsmodule (`selectionsteps`, `dis_surviving_xyzplots`) kommen weiterhin aus `MuonBackground`. Gegenüber dem Original ist für die Dateien des newMuDIS-Generators geändert:
- **DIS-Vertex:** Startpunkt der letzten MCTrack mit `mother == 0`, also einer DIS-Tochter. `MCTrack[0]` ist das einlaufende Myon und startet weiter vorne. Die ersten Töchter können weiche Teilchen des Myons sein, deren `fW` gleich dem Myongewicht ist.
- **Gewicht:** `wDIS · σ · N_A · 1e-27 · n_Spill`. Dabei ist `wDIS` das `fW` der DIS-Töchter (= w_mu · ρ · L / N_DIS) direkt aus der Datei, ohne `helium_rhoL`-Neuberechnung. σ ist vorerst **1 mb** (`SIGMA_DIS_MB`), weil `muDIS_xsec` in den Dateien −1 ist. Die Gewichte stimmen also relativ zueinander, sind aber noch nicht absolut normiert.
- **Positions-Plots** (`plots_*/<region>_pos.png`): Sie kommen aus `MuonBackground/detector_layout.py`, nicht aus `MuonBackground/dis_surviving_xyzplots.py`. Dort ist das Zerfallsvolumen fest bei z = −2500…2500 cm gezeichnet (alte Geometrie), und die z-Achse endet bei 3800 cm. `detector_layout.py` liest Target, MHS, MS1–MS7, UBT, Zerfallsvolumen mit SBT, T1–T4, Magnet, TD und Calo-Ebene aus der Geo-Datei. Ein SND wird nur gezeichnet, wenn die Geometrie eins enthält. Zusätzlich liegt im Ergebnisordner `detector_layout.txt`: z-Anfang, z-Ende, Länge und x/y-Ausdehnung jeder Komponente, gelesen aus der Geo-Datei. Nur die Geometrie ansehen: `python3 ../MuonBackground/detector_layout.py <geo-datei> layout.png`.
- **Eingabe:** sucht rekursiv nach `*_rec.root`. Sim-Datei (`X.root`) und Geometrie (`geo_X.root`) müssen im selben Ordner liegen.

### Eingabe prüfen

`analysis/check_inputs.py` liest die gefilterten Eingabedateien mit uproot, ohne FairShip. Es vergleicht die zwei Unterordner, die es zu fast jedem Ordner gibt, und listet übervolle Events:

```bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
python3 analysis/check_inputs.py --out full_SBT_reco/input_check
```

Es schreibt `files.csv`, `pairs.csv` und `busy_events.csv`. Für `full_SBT_reco` (Stand 2026-11-20): 93 von 97 Ordnern haben zwei Unterordner mit gleicher `master`-Datei und gleichen Quellen. 38 Paare enthalten genau dieselben Events, die übrigen 55 zu 87–99 %. **Von 8323 Events sind nur 4287 verschieden.** Die Analyse würde also etwa doppelt zählen, wenn sie beide Unterordner nimmt.

**Was `check` prüft (läuft auch vor jedem Submit):**
- Der Worktree ist auf dem richtigen Branch und hat keine uncommitteten Änderungen (`pixi.lock` wird ignoriert).
- Die Calo-PID ist vorhanden.
- ACTS ist vorhanden (`build/lib/libShipActsTracking.so`).
- Keine C++-Quelle ist neuer als der Build. Sonst zuerst `pixi cvmfs build` ausführen.
- Die Eingabedateien sind lesbar.

## Wo liegt was

```
newMuonDIS/
├── prod                  einziger Befehl, den du brauchst
├── analysis/
│   └── dis-analysis-newmudis.py   DIS-Analyse für newMuDIS-Dateien
├── pipeline/
│   ├── reco.sh/.sub      Reco einer Eingabedatei (ACTS + Calo-PID)
│   └── ana.sh/.sub       Analyse einer Produktion, ein Job pro Kanal
└── <produktion>/
    ├── config.sh         FairShip-Worktree, Branch, Eingabe, Ausgabeordner
    ├── submissions.log   welcher Cluster mit welchem Commit lief
    └── logs/reco/, logs/ana/   Condor-Logs und die Joblisten (joblist_<zeit>.txt)

/eos/user/j/jaweiss/newMuonDIS/<produktion>/
├── <hash>/<hash>/<n>/    gleiche Ordnerstruktur wie die Eingabe
│   ├── muonDis_..._filtered_rec.root
│   ├── muonDis_..._filtered_reco.log
│   └── muonDis_..._filtered.root, geo_muonDis_..._filtered.root   (Sim + Geo, von Hand kopiert)
└── analysis/<produktion>_cut_.../   Ergebnisse von ./prod ana
```

`reco.sh` kopiert Sim und Geo **nicht** mit, beide wurden einmalig von Hand aus der Eingabe kopiert. Die Analyse braucht sie neben der `_rec.root`.

## Neue Produktion hinzufügen

Lege einen Ordner mit einer `config.sh` an:

```bash
FAIRSHIP=/afs/cern.ch/work/j/jaweiss/FairShip_latest
BRANCH=latest
INPUT_BASE=/eos/experiment/ship/user/ammagnan/MuonDIS/...
INPUT_PATTERN='*/*/*/muonDis_*_filtered.root'
INPUT_SELECT='.filter.path_length_branches'   # optional: jq-Filter auf die .json, leer = alle Dateien
EOS_BASE=/eos/user/j/jaweiss/newMuonDIS/<produktion>
```
