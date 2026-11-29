# Copy of MuonBackground/selectionsteps.py (2026-11-22) for newMuonDIS/analysis/dis-analysis-newmudis.py, changes:
#  - selection_steps: cutflow of A. Magnan (neutrino IS selection): good tracks, TD hit, DOCA, fiducial,
#    IP<250, IP<10, exactly 1 candidate, then PID and SBT extrapolation veto
#  - no backfill (_bf rows) in Sel.txt
#  - efficiencies (EffPID, EffCuts, mumu origin) and the TestVetos plots removed for now, to be rebuilt for this flow
import sys
from collections import defaultdict
from tabulate import tabulate
# ---------- module-level config variables (set via init_config) ----------#
channel = None
partial_IP_cut = None
SBTVeto = None
ana_part = None
x0 = None
x1 = None
y0 = None
y1 = None
options_tag = None
event_log_lines = []
xyz_groups = {}
pdg_name_map = {}
selection_steps = []
region_labels = []

def init_config(cfg_dict):
    for k, v in cfg_dict.items():
        setattr(sys.modules[__name__], k, v)

region_labels = ['helium','LiSc','inner_wall','outer_wall','rib','UBT']

# Steps 2-7 count an event if any candidate passes that cut and all before it; step 8 needs the event's only
# candidate to have passed them all. The indices are used in dis-analysis-newmudis.py, keep both in sync.
selection_steps = [
    'DIS in region',                                  # 0
    'has reco candidate',                             # 1
    '2 tracks, opposite charge',                      # 2
    'nDoF>25 & chi2/ndf<5 & p>1GeV',                  # 3
    'TD hit (both tracks)',                           # 4
    'DOCA<1cm',                                       # 5
    'fiducial (walls>5cm, entrance>20cm, 4 stations)',# 6
    'IP<250cm',                                       # 7
    'IP<10cm (semilep) / IP<IP(z) (dilep)',           # 8
    'exactly 1 reco candidate',                       # 9
    'incl. final state PID',                          # 10
    'SBT extrapolation veto',                         # 11
]                                                     # 12: 'mass > 0.15 GeV', appended with --mass_cut
STEP_VETO = 11

 # add combined cut as last step, with different name if not applying cuts
sbt_region_names = {'LiSc','VetoInnerWall','VetoOuterWall','VetoLongitRib'}
sbt_regions = ['LiSc', 'inner_wall', 'outer_wall', 'rib'] # region labels summed up in the SBT(sum) row
region_map = { # geometry volume base name -> region label
    'DecayVacuum': 'helium',
    'LiSc': 'LiSc',
    'VetoInnerWall': 'inner_wall',
    'VetoOuterWall': 'outer_wall',
    'VetoLongitRib': 'rib',
    'VetoVerticalRib': 'rib',
    'glass': 'UBT'
}

# ---------- setting histograms and dictionaries ----------#
counts = {reg: [0.0 for _ in selection_steps] for reg in region_labels} #counts[region][step_index] creates empty table
counts_raw = {reg: [0 for _ in selection_steps] for reg in region_labels} #same but unweighted counts

def set_regions(labels, sbt_labels, sbt_names, basename_map):
    """Replace the LiSc region definitions, e.g. for the steel support geometry.
    Changes everything in place, so names imported via 'from selectionsteps import ...' stay valid.
    Call before anything is filled (and before the mass_cut padding of counts)."""
    region_labels[:] = labels
    sbt_regions[:] = sbt_labels
    sbt_region_names.clear()
    sbt_region_names.update(sbt_names)
    region_map.clear()
    region_map.update(basename_map)
    counts.clear()
    counts.update({reg: [0.0 for _ in selection_steps] for reg in region_labels})
    counts_raw.clear()
    counts_raw.update({reg: [0 for _ in selection_steps] for reg in region_labels})
h = {} # will store the histogram objects
xy_weight_sums = defaultdict(float)  # track total weights for xy_at_UBT histograms
xy_weight_inside = defaultdict(float)  # track inside-UBT weight totals for xy_at_UBT histograms
xy_weight_outside = defaultdict(float)  # track outside-UBT weight totals for xy_at_UBT histograms
xy_weight_counts = defaultdict(int)  # track total candidate counts for xy_at_UBT histograms
xy_weight_inside_counts = defaultdict(int)  # track inside-UBT candidate counts for xy_at_UBT histograms
xy_weight_outside_counts = defaultdict(int)  # track outside-UBT candidate counts for xy_at_UBT histograms
xy_weight_outside_masses = defaultdict(list)  # track candidate masses (GeV) for outside-UBT hits, for xy_at_UBT histograms
mu_origin_counts = [] #Tracks the origin of remaining events after cuts and veto are applied

def record_xy_weight(key, x_val, y_val, weight, mass=None):
    """Accumulate weight sums and inside/outside counts for xy_at_UBT plots."""
    xy_weight_sums[key] += weight
    xy_weight_counts[key] += 1
    inside = (x_val >= x0) and (x_val <= x1) and (y_val >= y0) and (y_val <= y1)
    if inside:
        xy_weight_inside[key] += weight
        xy_weight_inside_counts[key] += 1
    else:
        xy_weight_outside[key] += weight
        xy_weight_outside_counts[key] += 1
        if mass is not None:
            xy_weight_outside_masses[key].append(mass)

def persist_xy_weight_sums(outfile_base):
    """
    Collect sum of weights for xy_at_UBT histograms, print them, and save to a text file.
    The text file shares the analysis output prefix (same as the ROOT file) with suffix 'xy_weight_sums.txt'.
    """
    if not xy_weight_sums:
        return
    lines = ["Sum of weights for xy_at_UBT histograms (total / inside UBT / outside UBT):\n"]
    for key in sorted(xy_weight_sums.keys()):
        total = xy_weight_sums[key]
        inside = xy_weight_inside.get(key, 0.0)
        outside = xy_weight_outside.get(key, 0.0)
        total_count = xy_weight_counts.get(key, 0)
        inside_count = xy_weight_inside_counts.get(key, 0)
        outside_count = xy_weight_outside_counts.get(key, 0)
        outside_tag = f"{outside_count}"
        if outside_count > 0:
            masses = xy_weight_outside_masses.get(key, [])
            mass_str = ", ".join(f"{m:.4f}" for m in masses)
            mass_label = "mass" if outside_count == 1 else "masses"
            outside_tag = f"{outside_count} - with {mass_label} {mass_str}"
        lines.append(
            f"{key}: total={total} ({total_count}), inside={inside} ({inside_count}), "
            f"outside={outside} ({outside_tag})\n"
        )
    txt_path = outfile_base + 'xy.txt'
    try:
        with open(txt_path, 'w') as txt_out:
            txt_out.writelines(lines)
        print(f"Saved xy_at_UBT weight sums to {txt_path}")
    except Exception as e:
        print(f"Warning: could not save xy_at_UBT weight sums to {txt_path} ({e})")

def _persist_cutflow(table, fname, outfile_base):
    """Cutflow per region + SBT(sum) row to <outfile_base><fname>, no backfill."""
    n = len(selection_steps)
    rows = [[reg] + [f"{v:.6g}" for v in table.get(reg, [0] * n)] for reg in region_labels]
    rows.append(['SBT(sum)'] + [f"{sum(table.get(r, [0] * n)[i] for r in sbt_regions):.6g}" for i in range(n)])
    txt_path = outfile_base + fname
    try:
        with open(txt_path, 'w') as txt_out:
            txt_out.write(tabulate(rows, headers=['region'] + selection_steps, tablefmt='grid') + '\n')
        print(f"Selection table to {txt_path}")
    except Exception as e:
        print(f"Warning: could not save selection table to {txt_path} ({e})")

def persist_selection_table(outfile_base):
    """Weighted cutflow per region -> Sel.txt"""
    _persist_cutflow(counts, 'Sel.txt', outfile_base)

def persist_selection_rawtable(outfile_base):
    """Unweighted cutflow per region -> SelRaw.txt"""
    _persist_cutflow(counts_raw, 'SelRaw.txt', outfile_base)

def persist_mu_origin_counts(outfile_base):
    """Write muon origin list (DIS region + mother PDG pairs + mass) to txt."""
    if not mu_origin_counts:
        return
    rows = []
    for region_label, pdg1, pdg2, mass in mu_origin_counts:
        name1 = pdg_name_map.get(pdg1, str(pdg1))
        name2 = pdg_name_map.get(pdg2, str(pdg2))
        rows.append([region_label, f"{pdg1}, {pdg2}", f"{name1}, {name2}", mass])
    headers = ['DIS region', 'origin of muons (mother PDG, sorted)', 'origin of muons (names, sorted)', 'invariant mass (GeV)']
    table_str = tabulate(rows, headers=headers, tablefmt='grid')
    txt_path = outfile_base + 'MuOrigin.txt'
    try:
        with open(txt_path, 'w') as txt_out:
            txt_out.write(table_str + '\n')
        print(f"Mu origin counts table to {txt_path}")
    except Exception as e:
        print(f"Warning: could not save mu origin counts to {txt_path} ({e})")

def persist_SBT_stats(outfile_base):
    """Write infos on remaimning events about SBT hits and vertex positions to a text file."""
    if not event_log_lines:
        return
    txt_path = outfile_base + 'SBTstats.txt'
    try:
        with open(txt_path, 'w') as txt_out:
            txt_out.writelines(event_log_lines)
        print(f"Saved SBT stats to {txt_path}")
    except Exception as e:
        print(f"Warning: could not save SBT stats to {txt_path} ({e})")

def region_label_from_basename(base):
    return region_map.get(base)

def update_selection_counts(region_label, step_index,weight):
    """Accumulate weighted counts for the given region and selection step."""
    if region_label not in counts:
        return
    if step_index < 0 or step_index >= len(selection_steps):
        return
    counts[region_label][step_index] += weight

def update_selection_rawcounts(region_label, step_index):
    """Accumulate UNWEIGHTED counts for the given region and selection step."""
    if region_label not in counts:
        return
    if step_index < 0 or step_index >= len(selection_steps):
        return
    counts_raw[region_label][step_index] += 1

def _xyz_ensure(key):
    """Ensure key exists in xyz_groups."""
    if key not in xyz_groups:
        xyz_groups[key] = {
            'pts': {
                'reco': {'zx': [[], []], 'zy': [[], []], 'xy': [[], []]},
                'ip':   {'zx': [[], []], 'zy': [[], []], 'xy': [[], []]},
            },
            'has_ip': True,
            'files': set(),
        }
    return xyz_groups[key]
