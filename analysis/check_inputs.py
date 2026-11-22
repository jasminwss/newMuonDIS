#!/usr/bin/env python3
"""Check the filtered newMuDIS input files of a production: per file, per pair of sibling folders, busy events.

Layout of the input: <base>/<A>/<B>/<n>/muonDis_..._filtered.root (+ .json, geo_...). Most <A> have two <B>
folders with the same file name. This script shows whether such siblings are duplicates (same events) or
independent samples, and which events have so many straw hits that the ACTS reco takes very long.

Runs without FairShip, with uproot from an LCG view:
    source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
    python3 check_inputs.py --base <INPUT_BASE> --out <folder>

Event identity: material, DIS vertex (start of the last MCTrack with mother 0 = a DIS daughter, rounded to
1 mm) and the Pythia beam momentum. muDIS_muEntry/disIndex are not used, they are indices into the filtered tree.

Output in --out: files.csv (one line per file), pairs.csv (one line per sibling pair), busy_events.csv
(events with more than --busy straw points), and a summary on stdout.
"""
import argparse
import csv
import filecmp
import glob
import itertools
import json
import os
import sys
from collections import Counter, defaultdict

import numpy as np
import uproot

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('--base', default='/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026_2018/261105/production/replayfilter')
parser.add_argument('--pattern', default='*/*/*/muonDis_*_filtered.root')
parser.add_argument('--out', default='.', help='folder for the csv files')
parser.add_argument('--busy', type=int, default=2000, help='straw points per event above which an event counts as busy')
parser.add_argument('--limit', type=int, default=None, help='only the first N files (test)')
options = parser.parse_args()

BRANCHES = ['MCTrack/MCTrack.fMotherId', 'MCTrack/MCTrack.fStartX', 'MCTrack/MCTrack.fStartY',
            'MCTrack/MCTrack.fStartZ', 'MCTrack/MCTrack.fW', 'muDIS_material', 'muDIS_pPythia',
            'strawtubesPoint/strawtubesPoint.fTrackID']


def read_file(path):
    """Per-file numbers and the list of event keys."""
    t = uproot.open(path)['cbmsim']
    a = t.arrays(BRANCHES, library='np')
    keys, w_dis, w_mu, nstraw, materials = [], [], [], [], Counter()
    for i in range(t.num_entries):
        mother = a['MCTrack/MCTrack.fMotherId'][i]
        daughters = np.nonzero(mother == 0)[0]
        if len(daughters) == 0:
            raise RuntimeError(f'{path} entry {i}: no MCTrack with mother 0')
        j = daughters[-1]  # DIS daughters come after the soft particles of the muon
        x, y, z = (a[f'MCTrack/MCTrack.fStart{c}'][i][j] for c in 'XYZ')
        mat = str(a['muDIS_material'][i])
        keys.append((mat, round(float(x), 1), round(float(y), 1), round(float(z), 1),
                     round(float(a['muDIS_pPythia'][i]), 3)))
        w_dis.append(float(a['MCTrack/MCTrack.fW'][i][j]))
        w_mu.append(float(a['MCTrack/MCTrack.fW'][i][0]))
        nstraw.append(len(a['strawtubesPoint/strawtubesPoint.fTrackID'][i]))
        materials[mat] += 1

    meta = {}
    js = path[:-len('.root')] + '.json'
    if os.path.exists(js):
        with open(js) as f:
            j = json.load(f)
        prod = j.get('production', {})
        meta = {'master': os.path.basename(prod.get('master', '')),
                'sources': prod.get('sources', []),
                'selected_json': j.get('filter', {}).get('events_selected')}
    nstraw = np.array(nstraw)
    return {
        'path': path, 'events': t.num_entries, 'keys': keys, 'nstraw': nstraw, 'w_dis': w_dis,
        'sum_wDIS': sum(w_dis), 'w_mu': sorted(set(round(w, 4) for w in w_mu)),
        'materials': materials, 'size_kB': os.path.getsize(path) // 1024, **meta,
    }


files = sorted(glob.glob(os.path.join(options.base, options.pattern)))
if options.limit:
    files = files[:options.limit]
if not files:
    sys.exit(f'no files {options.base}/{options.pattern}')
print(f'{len(files)} files in {options.base}', flush=True)

info = {}
for n, path in enumerate(files):
    try:
        info[path] = read_file(path)
    except Exception as e:
        print(f'ERROR reading {path}: {e}', flush=True)
    if (n + 1) % 20 == 0:
        print(f'  {n + 1}/{len(files)} read', flush=True)

rel = lambda p: os.path.relpath(p, options.base)
os.makedirs(options.out, exist_ok=True)

# ---------- per file ----------
with open(os.path.join(options.out, 'files.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['file', 'size_kB', 'events', 'events_json', 'sum_wDIS', 'w_mu', 'straw_median', 'straw_max',
                f'busy_events(>{options.busy})', 'materials', 'master'])
    for p, d in info.items():
        w.writerow([rel(p), d['size_kB'], d['events'], d.get('selected_json'), f"{d['sum_wDIS']:.6g}",
                    ' '.join(map(str, d['w_mu'])), int(np.median(d['nstraw'])), int(d['nstraw'].max()),
                    int((d['nstraw'] > options.busy).sum()),
                    ' '.join(f'{m}:{c}' for m, c in d['materials'].most_common()), d.get('master', '')])

# ---------- busy events ----------
busy = []
with open(os.path.join(options.out, 'busy_events.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['file', 'entry', 'straw_points', 'material', 'dis_z'])
    for p, d in info.items():
        for i in np.nonzero(d['nstraw'] > options.busy)[0]:
            k = d['keys'][i]
            w.writerow([rel(p), int(i), int(d['nstraw'][i]), k[0], k[3]])
            busy.append((rel(p), int(i), int(d['nstraw'][i])))

# ---------- sibling pairs: same <A>, different <B> ----------
groups = defaultdict(list)
for p in info:
    groups[rel(p).split(os.sep)[0]].append(p)

pair_rows, verdicts = [], Counter()
for parent, members in sorted(groups.items()):
    for p1, p2 in itertools.combinations(sorted(members), 2):
        d1, d2 = info[p1], info[p2]
        s1, s2 = Counter(d1['keys']), Counter(d2['keys'])
        common = sum((s1 & s2).values())
        union = sum((s1 | s2).values())
        same_name = os.path.basename(p1) == os.path.basename(p2)
        same_master = d1.get('master') == d2.get('master') and bool(d1.get('master'))
        same_sources = d1.get('sources') == d2.get('sources') and bool(d1.get('sources'))
        identical_bytes = filecmp.cmp(p1, p2, shallow=False)
        if s1 == s2:
            verdict = 'duplicate (same events)'
        elif common == 0:
            verdict = 'independent (no common event)'
        else:
            verdict = 'partial overlap'
        verdicts[verdict] += 1
        pair_rows.append([parent, rel(p1), rel(p2), same_name, same_master, same_sources, identical_bytes,
                          d1['events'], d2['events'], common, f'{common / union:.3f}' if union else '',
                          f"{d1['sum_wDIS']:.6g}", f"{d2['sum_wDIS']:.6g}",
                          int(d1['nstraw'].max()), int(d2['nstraw'].max()), verdict])

with open(os.path.join(options.out, 'pairs.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['parent', 'file1', 'file2', 'same_name', 'same_master', 'same_sources', 'identical_bytes',
                'events1', 'events2', 'common_events', 'overlap(common/union)', 'sum_wDIS1', 'sum_wDIS2',
                'straw_max1', 'straw_max2', 'verdict'])
    w.writerows(pair_rows)

# ---------- summary ----------
all_keys = Counter(k for d in info.values() for k in d['keys'])
n_events = sum(d['events'] for d in info.values())
n_unique = len(all_keys)
print()
print(f'files read: {len(info)}/{len(files)}, events: {n_events}, unique events (material+vertex+p): {n_unique}')
print(f'events appearing more than once: {sum(c - 1 for c in all_keys.values() if c > 1)}')
first_weight = {}
for d in info.values():
    for k, wd in zip(d['keys'], d['w_dis']):
        first_weight.setdefault(k, wd)
print(f'sum wDIS all events: {sum(d["sum_wDIS"] for d in info.values()):.6g}, '
      f'unique events only: {sum(first_weight.values()):.6g}')
print(f'parent folders: {len(groups)}, by number of subfolders: '
      f'{dict(sorted(Counter(len(m) for m in groups.values()).items()))}')
print('sibling pairs:', dict(verdicts))
same_meta = sum(1 for r in pair_rows if r[4] and r[5])
print(f'  pairs with same master and same sources: {same_meta}/{len(pair_rows)}, byte-identical: '
      f'{sum(1 for r in pair_rows if r[6])}')
print(f'busy events (>{options.busy} straw points): {len(busy)} in {len({b[0] for b in busy})} files')
for b in sorted(busy, key=lambda b: -b[2])[:10]:
    print(f'  {b[2]:6d} straw points  entry {b[1]:3d}  {b[0]}')
print(f'materials: {dict(sum((d["materials"] for d in info.values()), Counter()).most_common())}')
print(f'written: {", ".join(os.path.join(options.out, n) for n in ("files.csv", "pairs.csv", "busy_events.csv"))}')
