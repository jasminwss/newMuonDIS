# Offene Fragen: dis-analysis-newmudis.py

Stand 21.11.2026. Normierung laut A. Magnan (Mail vom 21.11.):

    eventWeight * sigma_DIS * 1e-27 * N_A * SUMW_TOT / SUMW_SAMPLES * n_spill

- `SUMW_TOT = 3.4428233e9` (ganzes 2018-Sample, 50 cm vor dem Shield-Ende, = 1 Spill)
- `SUMW_SAMPLES = 55814197.2254` (Summe der prepareEvents-Records der 97 neueren replayfilter-Files)
- `sigma_DIS = 0.006 mb` (Platzhalter, bis die neuen Files den analytischen Wirkungsquerschnitt haben)
- `eventWeight`: `w_DIS` (fW der DIS-Töchter = w_mu * rho*L / nDISgen), wenn das Paar mindestens eine
  DIS-Spur hat; sonst `w_mu` (MCTrack[0].fW), ohne sigma.

Eingebaut ist bisher nur der DIS-Fall, als **ein Gewicht pro Event** (`define_muon_weight`).

## 1. Wie werden Paare nur aus weichen Spuren gewichtet?

Weiche Spuren sind Teilchen, die das Myon unterwegs ohne DIS erzeugt (Mutter 0, fW = w_mu).

- Jedes Eingangsmyon wird einmal pro erzeugter DIS kopiert: `muDIS_nGenerated` hat 10 Einträge
  (MS, UBT, SBTsens, SBTfr, SSTsens, SSTfr, HE, AIR, HeBalloon, REST), meist 100 pro durchquertem
  Volumen, `-1` = nicht durchquert. Ein Myon steckt so in 300–800 Events.
- Mit vollem `w_mu` würde ein weiches Paar 300–800-fach gezählt.
- Durch die Zahl der Kopien zu teilen reicht nicht: Weiche Spuren werden nur bis zum DIS-Vertex
  übernommen (`NewMuDISGenerator.cxx`: `softP.GetStartZ() <= DISvz`). Ein weiches Teilchen steckt nur
  in den Kopien, deren DIS-Vertex weiter hinten liegt. Deren Zahl lässt sich aus den gefilterten
  Files nicht ablesen.

**Frage an A. Magnan:** `w_mu / Summe(muDIS_nGenerated >= 0)`, nur die Kopien mit DIS-Vertex hinter
dem weichen Vertex, oder weiche Paare ganz aus der Muon-Background-Simulation nehmen statt aus dem
DIS-Sample?

## 2. Paarweise oder eventweise Gewichte in den Effizienz-Zählern?

Das Gewicht hängt vom Paar ab (DIS+DIS oder DIS+soft: w_DIS; soft+soft: w_mu), die Zähler sind aber
pro Event:

- `pid_eff_counts`, `cut_eff_counts` über die `*_any`-Flags (ein Eintrag pro Event, wenn irgendein
  Kandidat den Cut besteht)
- `update_selection_counts` (Selektionskette)
- Histogramme wie `Energy_distribution` werden pro Kandidat gefüllt, aber mit dem Event-Gewicht.

Ein Event kann mehrere Kandidaten haben, einige mit DIS-Spur, andere nur weich. Offen:

- **Vorschlag:** Ein Event bekommt pro Cut `w_dis`, wenn ein Kandidat, der diesen Cut besteht, eine
  DIS-Spur hat, sonst `w_soft`. Die Histogramme pro Kandidat bekommen das Gewicht ihres Kandidaten.
- **Alternative:** Alles pro Kandidat zählen. Dann ist es aber keine Event-Effizienz mehr.
- **Nötig:** DIS oder soft pro Spur bestimmen, über `fitTrack2MC` und die Mutterkette bis zur
  Primärspur. Ist die Primärspur im DIS-Block am Ende von MCTrack (letzte Spuren mit Mutter 0,
  fW = w_DIS), ist die Spur DIS, sonst soft. Bei `fitTrack2MC = -1` (keine MC-Zuordnung) ist noch
  offen, was gilt.

## 3. Weitere Punkte

- `SUMW_SAMPLES` stimmt nur für die vollen 97 Files; bei `--test` oder Teilmengen ist es falsch.
  Später aus den Metadaten pro File lesen (gemergte Files von A. Magnan mit summierten Metadaten).

