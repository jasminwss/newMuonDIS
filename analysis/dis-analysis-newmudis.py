# Analysis of the new muon DIS samples (newMuDIS generator, e.g. TRY2026_2018 replayfilter), see ../README.md.
# Copy of MuonBackground/FS_26.10/dis-analysis-git-acts.py (2026-11-20) with these changes:
#  - input: the X_rec.root files in --filelist (./prod ana writes it) or every <dir>/**/X_rec.root under --paths,
#    with the sim file X.root and geo_X.root next to it
#  - DIS vertex: start of the last MCTrack with mother 0 (the DIS daughters). MCTrack[0] is the incoming muon and
#    starts upstream, MCTrack[1..] can be soft particles of the muon (those carry the muon weight)
#  - weight: wDIS from the root file (fW of the DIS daughters = w_mu * rho * L / N_DIS), no helium_rhoL recomputation,
#    times sigma_DIS (muDIS_xsec of the replayfilter, else A. Magnan's formula from muDIS_pPythia, else 0.006 mb)
#  - soft-soft candidates (both tracks from soft particles of the muon) get the muon weight w_mu (no sigma);
#    events and candidates per cut step and muDIS_material -> StepTables.txt
#  - output folder from --outdir

import ROOT, os
from argparse import ArgumentParser
from ShipGeoConfig import load_from_root_file
import rootUtils as ut
from array import array
import numpy as np

#from rootpyPickler import Unpickler
import ROOT, os, sys, glob, re, pickle
# shared modules (selectionsteps, vertexeff) are the ones of MuonBackground; xyz plots from detector_layout.py (also in MuonBackground)
sys.path.insert(0, '/afs/cern.ch/work/j/jaweiss/private/MuonBackground')
import shipRoot_conf  # loads the FairShip/Pythia libraries (and GenFit, still needed by some FairShip classes)
from shipTrackAccess import track_info, uses_acts  # ACTS RecoTracks only (reco with --trackFitter acts)
from argparse import ArgumentParser
from collections import defaultdict, Counter
from tabulate import tabulate

import detector_layout as xyzplots  # MuonBackground/detector_layout.py: layout from the geo file
import selectionsteps_newmudis as selectionsteps  # own copy next to this script: cutflow of A. Magnan, no backfill
from selectionsteps_newmudis import (STEP_VETO, region_labels, selection_steps, sbt_region_names, h,
    counts, counts_raw, xy_weight_sums, xy_weight_inside, xy_weight_outside,
    xy_weight_counts, xy_weight_inside_counts, xy_weight_outside_counts,
    mu_origin_counts,
    record_xy_weight, persist_xy_weight_sums, persist_selection_table,
    persist_selection_rawtable,
    persist_mu_origin_counts, persist_SBT_stats,
    region_label_from_basename,
    _xyz_ensure, set_regions
)

# ---------- setting up argument parser ----------#
parser = ArgumentParser()
parser.add_argument('--test', dest='testing_code', help='Run Test', required=False, action='store_true',default=False) # test option for the code
parser.add_argument('--path', dest='path', help='path to the DIS files', required=False, action='store')  # Made not required since we now can have multiple paths 
parser.add_argument('--paths', dest='paths', help='Comma-separated list of folders, searched recursively for *_rec.root (sim and geo_ file next to it)', required=False, action='store', default=None)
parser.add_argument('--filelist', dest='filelist', help='text file with *_rec.root files, one per line (sim and geo_ file next to each)', required=False, action='store', default=None)
parser.add_argument('--outdir', dest='outdir', help='folder for the results, <outdir>/<tag><options>/', required=False, action='store', default='/eos/user/j/jaweiss/newMuonDIS/results')
parser.add_argument('--trackinfo', dest='trackinfo', help='Should be activated when a print-output should be produced about all particles passing selection cuts', action='store_true', required=False) # more 
parser.add_argument('--cutSBTDIS', dest='cutSBTDIS', help='Argument to apply a cut only considering particles where DIS in SBT is only considered after a distance (cm) to decay vessel entrance (also these cells cannot apply veto).', default=None, action='store', required=False) #and Helium DIS can appear everywhere
parser.add_argument('--cutSBTDISiny', dest='cutSBTDISiny', help='Removes sclices of the SBT using the slice_sides_SBT function. There, no IS can appear in the SBT but also hits in there cannot Veto. ', default=None, action='store_true', required=False) #and Helium DIS can appear everywhere
parser.add_argument('--onlySBTDIS', dest='onlySBTDIS', help='Should be activated when only particles are considered with DIS in SBT', action='store_true', required=False)
parser.add_argument('--tag', dest='tag', action='store', default='', help='add a tag to produced file name', required=False) # argument for giving additional tag to file name
parser.add_argument('--nparts', type=int, default=None, help='split the sim files into NPARTS jobs (./prod with ANA_PARTS), needs --part or --merge')
parser.add_argument('--part', type=int, default=None, help='analyse part PART (0..NPARTS-1) of the sim files: state.pkl and plots.root to <outdir>/<tag><options>/parts/<PART>/')
parser.add_argument('--merge', action='store_true', default=False, help='add up the NPARTS parts into the usual results in <outdir>/<tag><options>/ (same options as the parts)')
#parser.add_argument('--ip_cut', dest='ip_cut', help='argument to apply a cut on the impact parameter, ip in cm', default=None, action='store', required=False) ####new will be overwritten if a channel is chosen!
# does not work anymore because ip_cut is set by choosing the channel
parser.add_argument('--channel', dest='channel', help='argument to choose between fullreco and partialreco (applies ip cut automatically)', default=None, action='store', required=True)
parser.add_argument('--PID', dest='PID', help='Should be activated when PID selection should be applied', default=False, action='store_true', required=False) # argument to apply PID selection 
parser.add_argument('--steel', dest='steel', help='SBT is only the steel support structure (no LiSc, e.g. TRY2026_2018_SBTss): steel regions, no SBT veto', default=False, action='store_true', required=False)
parser.add_argument('--SBTVeto', dest='SBTVeto', help='argument to choose between threshhold 0, 45, 90 MeV', default=None, action='store', required=False)
parser.add_argument('--dist2iWall', dest='dist2iWall', help='argument to choose from which distance to decay vessel inner wall (cm) vertices will be considerd (standard: 5cm)', default=None, action='store', required=False)
parser.add_argument('--mass_cut', dest='mass_cut', help='Should be activated when a mass cut at 0.15 GeV should be applied', default=False, action='store_true', required=False) # argument to apply a mass cut > 0.15 GeV
parser.add_argument('--partial_IP_cut', dest='partial_IP_cut', help='Argument to apply a cut on the impact parameter for the partial reco. channel, ip in cm', default=None, action='store', required=False) ####can be used instead of the dileptonic_ip_tresh for the partial reco. channel
sin_cut = parser.add_mutually_exclusive_group()
sin_cut.add_argument('--single', dest='single', help='flag for single track analysis', default=False, action='store_true', required=False) # argument declaring single track analysis
sin_cut.add_argument('--cut', dest='cut', help='flag if signal selection cuts (apart from impact parameter) should be applied, needs candidate events, so not compatible with single tracks', default=False, action='store_true', required=False) # argument to apply all cuts considered for candidate events, except impact parameter (there is a plot of ip distribution)
sin2_cut = parser.add_mutually_exclusive_group()
sin2_cut.add_argument('--no_rectangle', dest='no_rectangle', help='Should be activated to NOT draw a rectangle for UBT boundaries in xy at z of UBT plots', default=False, action='store_true', required=False)   
sin2_cut.add_argument('--UBTdimension', dest='UBTdimension', help='Comma-separated x,y dimension of UBT', action='store', required=False)   


options = parser.parse_args() # with that you can then access the arguments by options.argument[dest]
if options.steel and options.SBTVeto:
    parser.error('--SBTVeto makes no sense with --steel: the steel support has no active SBT')
if (options.part is not None or options.merge) != bool(options.nparts) or (options.part is not None and options.merge):
    parser.error('--nparts needs exactly one of --part and --merge')
if options.part is not None and not 0 <= options.part < options.nparts:
    parser.error(f'--part must be in 0..{options.nparts - 1}')

ana_part = 'muon'

# ---------- define regions  ----------#
# volume base name (part before the first '_') -> region label; same non-SBT regions as dis-analysis-steel.py
lisc_region_map = {
    'DecayVacuum': 'helium',
    'HeBalloon': 'balloon',
    'LiSc': 'LiSc',
    'VetoInnerWall': 'inner_wall',
    'VetoOuterWall': 'outer_wall',
    'VetoLongitRib': 'rib',
    'VetoVerticalRib': 'rib',
    'vLongitRibY': 'rib', # longitudinal rib of the SBT frame (muDIS_material SBTfr)
    'glass': 'UBT',
    'UpstreamTaggerRegion': 'UBT', # UBT volume in the TRY2026 geometry
    'Magn': 'MS', # muon shield magnets Magn1..Magn7 (TRY2026), see normalise_basename
    'Tr1': 'stt1', # straw tracker station 1 (Tr1_1, Tr1_frame_...)
    'straw': 'stt1', # straw walls; straw_ exists in all 4 stations, but the DIS events are all in Tr1
    'gas': 'stt1', # straw gas (muDIS_material SSTsens)
    'cave': 'cave', # cavern air (cave_1)
    'Cavern': 'cavern' # cavern concrete (Cavern_1)
}
lisc_sbt_regions = ['LiSc', 'inner_wall', 'outer_wall', 'rib']
set_regions(
    labels=['helium', 'balloon'] + lisc_sbt_regions + ['MS', 'UBT', 'stt1', 'cave', 'cavern'],
    sbt_labels=lisc_sbt_regions,
    sbt_names={'LiSc', 'VetoInnerWall', 'VetoOuterWall', 'VetoLongitRib', 'vLongitRibY'},
    basename_map=lisc_region_map,
)
if options.steel:
    # steel support only (veto.cxx of the support-structure branch, names as in MuonBackground/FS_26.10/dis-analysis-steel.py),
    # non-SBT regions as above; VetoSteel* are the mother volumes, mapped too in case a vertex lands there
    steel_region_map = {k: v for k, v in lisc_region_map.items() if v not in lisc_sbt_regions}
    steel_region_map.update({
        # SteelFrameSide_Fkk_R/L -> SteelFrameSideR/L, see normalise_basename
        'SteelFrameSideL': 'frame_left', 'SteelFrameSideR': 'frame_right',
        'SteelFrameTop': 'frame_top', 'SteelFrameBottom': 'frame_bottom',
        'SteelLongitBeam': 'longit_beam', 'VetoSteelLongitBeam': 'longit_beam',
        'SteelCornerBeam': 'corner_beam', 'VetoSteelCornerBeam': 'corner_beam',
    })
    steel_sbt_regions = ['frame_top', 'frame_bottom', 'frame_left', 'frame_right',
                         'longit_beam', 'corner_beam'] # balloon replaces the inner wall
    set_regions(
        labels=['helium', 'balloon'] + steel_sbt_regions + ['MS', 'UBT', 'stt1', 'cave', 'cavern'],
        sbt_labels=steel_sbt_regions,
        sbt_names={base for base, reg in steel_region_map.items() if reg in steel_sbt_regions},
        basename_map=steel_region_map,
    )
    selection_steps[STEP_VETO] = 'no SBT veto (steel only)' # no active SBT, step always passes
selection_steps[9] = 'exactly 1 candidate passes steps 2-8'  # others may drop out earlier
unclassified_DIS = Counter() # base names of DIS volumes that are in none of the regions

if options.mass_cut:
    selection_steps.append('mass > 0.15 GeV')
    # counts/counts_raw were already built (in selectionsteps.py, at import time) with the
    # pre-append length, so pad them here to stay in sync with the now-longer selection_steps.
    for reg in counts:
        counts[reg].append(0.0)
    for reg in counts_raw:
        counts_raw[reg].append(0)

# Sel.txt/SelRaw.txt once more, split by the generator material label muDIS_material (MS, UBT, SBTsens, ...)
# instead of our geometry regions, for the cross-check with A. Magnan's truth numbers -> SelMat.txt/SelRawMat.txt
MATERIAL_ORDER = ['MS', 'UBT', 'SBTsens', 'SBTfr', 'SSTsens', 'SSTfr', 'HE', 'AIR', 'HeBalloon', 'REST']  # MuDISDefs.h
mat_counts = defaultdict(lambda: [0.0] * len(selection_steps))
mat_counts_raw = defaultdict(lambda: [0] * len(selection_steps))
mat_soft_counts = defaultdict(lambda: [0.0] * len(selection_steps))  # soft table of SelMat.txt, see soft_counts
mat_soft_counts_raw = defaultdict(lambda: [0] * len(selection_steps))
mat_not_in_region = Counter()  # material of DIS events that are in none of our regions (so in no cutflow)
_cur_material = None  # muDIS_material of the current event, set in main_analysis

def update_selection_counts(region_label, step_index, weight):
    selectionsteps.update_selection_counts(region_label, step_index, weight)
    mat_counts[_cur_material][step_index] += weight

def update_selection_rawcounts(region_label, step_index):
    selectionsteps.update_selection_rawcounts(region_label, step_index)
    mat_counts_raw[_cur_material][step_index] += 1

# soft events: only candidates with both tracks from soft particles of the muon (soft weight), added as a second
# table below the DIS table in Sel.txt/SelRaw.txt; the DIS table (counts/counts_raw) only counts the other candidates
soft_counts = defaultdict(lambda: [0.0] * len(selection_steps))
soft_counts_raw = defaultdict(lambda: [0] * len(selection_steps))

def persist_soft_tables(outfile_base):
    n = len(selection_steps)
    note = ("\nSoft events: only candidates whose two tracks both come from soft particles of the muon (not from the DIS),\n"
            "weight w_mu * SUMW_TOT/SUMW_SAMPLES * n_spill (no sigma). The table above only counts the other candidates\n"
            "(dis/unmatched) with the DIS weight. An event counts in a step if one candidate of that kind passes it and all\n"
            "steps before, so it can be in both tables. Step 0 has no candidates, so it is empty here.\n")
    for fname, table in (('Sel.txt', soft_counts), ('SelRaw.txt', soft_counts_raw)):
        rows = [[r] + [f"{v:.6g}" for v in table.get(r, [0] * n)] for r in region_labels]
        rows.append(['SBT(sum)'] + [f"{sum(table.get(r, [0] * n)[i] for r in selectionsteps.sbt_regions):.6g}" for i in range(n)])
        with open(outfile_base + fname, 'a') as out:
            out.write(note + tabulate(rows, headers=['region'] + selection_steps, tablefmt='grid') + '\n')

def persist_material_tables(outfile_base):
    mats = [m for m in MATERIAL_ORDER if m in mat_counts_raw] + sorted(set(mat_counts_raw) - set(MATERIAL_ORDER))
    note = (f"\nNot in the table: DIS events whose vertex volume is in none of our regions (muDIS_material: n): {dict(mat_not_in_region)}\n"
            if mat_not_in_region else '')
    soft_mats = [m for m in MATERIAL_ORDER if m in mat_soft_counts_raw] + sorted(set(mat_soft_counts_raw) - set(MATERIAL_ORDER))
    soft_note = "\nSoft events (as the soft table in Sel.txt): only soft-soft candidates, soft weight, step 0 empty.\n"
    for name, table, soft, fmt in (('SelMat.txt', mat_counts, mat_soft_counts, '{:.6g}'),
                                   ('SelRawMat.txt', mat_counts_raw, mat_soft_counts_raw, '{}')):
        text = ''
        for t, ms in ((table, mats), (soft, soft_mats)):
            rows = [[m] + [fmt.format(v) for v in t[m]] for m in ms]
            rows.append(['sum'] + [fmt.format(sum(t[m][i] for m in ms)) for i in range(len(selection_steps))])
            text += (soft_note if t is soft else '') + tabulate(rows, headers=['muDIS_material'] + selection_steps, tablefmt='grid') + '\n'
        with open(outfile_base + name, 'w') as out:
            out.write(text + note)
        print(f"Selection counts per muDIS_material to {outfile_base + name}")

# One table per cut step, rows muDIS_material, events and candidates (pairs) counted separately -> StepTables.txt
PID_CLASSES = ('lepton-lepton', 'lepton-hadron', 'other PID')
ORIGINS = ('dis', 'soft', 'unmatched')
step_tab = {}  # (step, muDIS_material) -> cell, see record_step
_cur_muon = None  # MCTrack[0] kinematics of the current event = input muon (muDIS_muEntry is not unique over files)

def _new_cell():
    return {'ev': 0, 'ev_w': 0.0, 'ev_w2': 0.0, 'mu': set(), 'pairs': 0, 'pair_w': 0.0, 'pair_w2': 0.0,
            'pid': Counter(), 'orig': Counter()}

def record_step(step, cands, ev_weight):
    """cands: [(weight, pid_class, origin)] of the candidates that pass this step (and all before)."""
    c = step_tab.setdefault((step, _cur_material), _new_cell())
    c['ev'] += 1
    c['ev_w'] += ev_weight
    c['ev_w2'] += ev_weight ** 2
    c['mu'].add(_cur_muon)
    for w, pid, orig in cands:
        c['pairs'] += 1
        c['pair_w'] += w
        c['pair_w2'] += w * w
        c['pid'][pid] += 1
        c['orig'][orig] += 1

def persist_step_tables(outfile_base):
    used = {m for _, m in step_tab}
    mats = [m for m in MATERIAL_ORDER if m in used] + sorted(used - set(MATERIAL_ORDER))
    headers = (['muDIS_material', 'MC events', 'distinct input muons', 'MC pairs'] + list(PID_CLASSES)
               + [f'{o} pairs' for o in ORIGINS] + ['event Σw ± √Σw²', 'pair Σw ± √Σw²'])
    out = ["Events and reco candidates (pairs) per cut step and muDIS_material.\n"
           "Pairs: candidates passing this step and all before. Pair origin from the MC truth of both tracks: dis if a\n"
           "track comes from the DIS block, soft if both come from soft particles of the muon, else unmatched.\n"
           "Pair weight: w_mu * SUMW_TOT/SUMW_SAMPLES * n_spill for soft pairs (no sigma), else the DIS weight.\n"
           "Event weight: DIS weight if a passing pair is dis or unmatched, else the soft weight. PID: calo PID.\n"]
    for s, name in enumerate(selection_steps):
        rows = []
        for m in mats + ['ALL']:
            cells = [step_tab.get((s, mm), _new_cell()) for mm in (mats if m == 'ALL' else [m])]
            tot = lambda k: sum(c[k] for c in cells)
            rows.append([m, tot('ev'), len(set().union(*(c['mu'] for c in cells))), tot('pairs')]
                        + [sum(c['pid'][p] for c in cells) for p in PID_CLASSES]
                        + [sum(c['orig'][o] for c in cells) for o in ORIGINS]
                        + [f"{tot('ev_w'):.3g} ± {tot('ev_w2') ** 0.5:.3g}",
                           f"{tot('pair_w'):.3g} ± {tot('pair_w2') ** 0.5:.3g}"])
        out.append(f"\nStep {s} | {name}\n" + tabulate(rows, headers=headers, tablefmt='grid') + '\n')
    if mat_not_in_region:
        out.append(f"\nNot in the tables: DIS events whose vertex volume is in none of our regions (muDIS_material: n): {dict(mat_not_in_region)}\n")
    with open(outfile_base + 'StepTables.txt', 'w') as f:
        f.writelines(out)
    print(f"Per-step tables to {outfile_base + 'StepTables.txt'}")


event_log_lines = []
pdg_name_map = { #maps PDG codes to names for common particles
    0: 'unknown',
    11: 'e-',
    -11: 'e+',
    13: 'mu-',
    -13: 'mu+',
    22: 'photon',
    111: 'pi0',
    211: 'pi+',
    -211: 'pi-',
    321: 'K+',
    -321: 'K-',
    2212: 'p',
    -2212: 'pbar',
    2112: 'n',
    -2112: 'nbar',
} 
xyz_groups = {}

# ---------- setting up test option ----------#
if options.testing_code:
     directory = os.path.join(options.outdir, 'test_')
     print('test option')
else:
     directory = options.outdir
     print('no test')

# ---------- extracting information from arguments ----------#
paths = options.paths # getting multiple paths if given 
#ip_cut = float(options.ip_cut) if options.ip_cut else None
tag = options.tag # tag for file name
cut = options.cut
trackinfo = options.trackinfo
no_rectangle = options.no_rectangle
UBTdimension = options.UBTdimension
cutSBTDIS = float(options.cutSBTDIS) if options.cutSBTDIS else None 
print("cutSBTDIS in cm:", cutSBTDIS)
onlySBTDIS = options.onlySBTDIS
print("onlySBTDIS flag:", onlySBTDIS)
PID = options.PID
print("Using PID selection?:", PID)
SBTVeto = int(options.SBTVeto) if options.SBTVeto else None
print("SBTVeto threshhold (MeV):", SBTVeto)
dist2iWall = float(options.dist2iWall) if options.dist2iWall else 5.0
print("Distance to inner wall cut (cm):", dist2iWall)
cutSBTDISiny = options.cutSBTDISiny
if cutSBTDISiny:
    print(r"cutSBTDISiny along $|y|<(z-z_{entrance}) \cdot 25 cm/(z_{exit}-z_{entrance})+15 cm$")
sf = ''
if options.single: sf = ' (single tracks)'
partial_IP_cut = int(options.partial_IP_cut) if options.partial_IP_cut else None


options_tag = ''
options_tag += 'cut_'
if options.steel:
    options_tag += 'steel_'
if options.single:
    options_tag += 'single_tracks_'
if UBTdimension:
    options_tag += f'UBTdim{UBTdimension}_'
if no_rectangle:
    options_tag += f'noRectangle_'
if cutSBTDIS:
    options_tag += f'cutSBT{cutSBTDIS}cm_'
if onlySBTDIS:
    options_tag += 'onlySBT_'
if PID:
    options_tag += 'PID_'
if SBTVeto:
    options_tag += f'SBTVeto{SBTVeto}MeV_'
if dist2iWall:
    options_tag += f'dist2iWall{dist2iWall}cm_'
if options.mass_cut:
    options_tag += 'mass0.15_'
if cutSBTDISiny is not None:
    options_tag += f'cutSBTDISiny_'
if partial_IP_cut:
    options_tag += f'IP{partial_IP_cut}cm_'
options_tag += 'caloPID_'

# ---------- setting up channel dependent parameters----------#
channel = options.channel
if channel == "partialreco":
    print(f"Partial Reco. (l l ν) channel Analysis starts now ")
    ip_cut=250
    # usually not used because the dileptonic_ip_tresh is more efficient
    # can by applied using --partial_IP_cut argument, which applies a cut on the impact parameter for the partial reco. channel, ip in cm
    # still needs to be activated because in cutflow i ask for "if ip_cut"
    # should be changed 
    finalstate='dileptonic'
    options_tag += 'dilep_'
    if partial_IP_cut:  # replaces IP(z) in step 8, see step8_ip_cut
        selection_steps[8] = f'IP<10 (semilep) / IP<{partial_IP_cut}cm (dilep)'
elif channel == "fullreco":
    print(f"Fully Reco. (l π) channel Analysis starts now ")
    ip_cut=10
    finalstate='semileptonic'
    options_tag += 'semilep_'
else: 
    raise RuntimeError("Unknown channel!")

# ---------- load geometry ----------#
# decay vessel z is taken from ShipGeo.decayVolume (geofile), not from geometry/veto_config_helium.yaml:
# its z0 (-2478 cm) is stale from the old geometry centred at z=0 and not used by FairShip to build the vessel

# ---------- setting up plots ----------#
bin_coord = 100 # #bins for all coordinates
low_x = -150 # lower limit x
high_x = 150 # upper limit x (and so on)
low_y = -150
high_y = 150
low_z = 3000 # decay vessel z = 3327..8330 cm (FS_26.10 geometry)
high_z = 9000

if UBTdimension:
    dims = options.UBTdimension.split(',')
    if len(dims) == 2:
        x_half = float(dims[0])/2
        y_half = float(dims[1])/2
        x0, x1 = -x_half, x_half
        y0, y1 = -y_half, y_half
        print(f'Using UBT dimensions: x: {x0} to {x1} cm, y: {y0} to {y1} cm')
    else:
        print('Error: UBTdimension argument must contain two comma-separated values for x and y dimensions.')
else:
    x0, x1 = -60, 60
    y0, y1 = -148.5, 148.5

keylist_hist = []
keylist_colz = []

item_list = ['all'] + region_labels

selectionsteps.init_config({
    'channel': channel,
    'partial_IP_cut': partial_IP_cut,
    'SBTVeto': SBTVeto,
    'ana_part': ana_part,
    'x0': x0, 'x1': x1, 'y0': y0, 'y1': y1,
    'options_tag': options_tag,
    'event_log_lines': event_log_lines,
    'xyz_groups': xyz_groups,
    'pdg_name_map': pdg_name_map,
})

for item in item_list:
    ut.bookHist(h, f'Massdistr_at_UBT_{item}', f'Massdistribution of Muons passing UBT{sf} - DIS in {item}, {finalstate}; Mass [GeV]',bin_coord,0,5)
    keylist_hist.append(f'Massdistr_at_UBT_{item}')
    ut.bookHist(h, f'xy_at_UBT_{item}', f'Muon crossing point at z plane of UBT{sf} - DIS in {item}, {finalstate}; x [cm]; y[cm]',bin_coord,low_x,high_x,bin_coord,low_y,high_y)
    keylist_colz.append(f'xy_at_UBT_{item}')
    xy_weight_sums[f'xy_at_UBT_{item}'] = 0.0
    if not no_rectangle:
        hist = h[f'xy_at_UBT_{item}']
        box = ROOT.TBox(x0, y0, x1, y1)
        box.SetLineColor(ROOT.kPink+3)
        box.SetLineWidth(3)
        box.SetFillStyle(0)
        hist.GetListOfFunctions().Add(box)

ut.bookHist(h, f'Dist2WallvsVtx_z', f'Distance to Wall vs z of IS vertex; z_vtx [cm]; d [cm]',50,low_z,high_z,40,0,200)
ut.bookHist(h, 'nDaughters', 'Daughter tracks per reco candidate (all candidates, before cuts); n daughters; weighted candidates', 10, -0.5, 9.5)


ut.bookHist(
    h,
    'Massdistr_at_UBT_helium_inside',
    f'Massdistribution of Muons passing UBT{sf} - DIS in helium, inside UBT, {finalstate}; Mass [GeV]',
    bin_coord, 0, 5)
ut.bookHist(h, f'Energy_distribution2', f'Energy distribution of Muons before PID cut; abs(p) [GeV]', 100,0,350)

ut.bookHist(
    h,
    'Massdistr_at_UBT_helium_inside',
    f'Massdistribution of Muons passing UBT{sf} - DIS in helium, inside UBT, {finalstate}; Mass [GeV]',
    bin_coord, 0, 5)

ut.bookHist(
    h,
    'Massdistr_at_UBT_helium_outside',
    f'Massdistribution of Muons passing UBT{sf} - DIS in helium, outside UBT, {finalstate}; Mass [GeV]',
    bin_coord, 0, 5
)

ut.bookHist(h, f'x-y-IS-SBT', f'x-y-distribution of vertices in SBT before cuts; x [cm]; y[cm]',bin_coord,low_x,high_x,bin_coord,low_y,high_y)
ut.bookHist(h, f'z-IS-SBT', f'z-distribution of vertices in SBT before cuts; z [cm]; Events',50,low_z,high_z)
ut.bookHist(h, f'z-IS-SBT-after-cuts', f'z-distribution of vertices in SBT after cuts; z [cm]; Events',50,low_z,high_z)
# vertexing efficiency (vertexeff.py) left out here: it still reads GenFit FitTracks and would abort ACTS events



# --steel: vertex x, y, z (1D) and xyz (3D) per DIS region and for all, truth (DIS vertex) and reco (candidate
# vertex), for all vertices ('all') and after the last applied cut ('cut'); filled in fill_vtx
VTX_KINDS = {'truth': 'DIS vertex (truth)', 'reco': 'candidate vertex (reco)'}
VTX_STAGES = {'all': 'all', 'cut': 'after the last cut'}
VTX_RANGE = {'x': (-400, 400), 'y': (-500, 500), 'z': (3000, 9000)}
if options.steel:
    for kind, kind_t in VTX_KINDS.items():
        for stage, stage_t in VTX_STAGES.items():
            for item in item_list:
                k = f'vtx_{kind}_{stage}_{item}'
                for c, (lo, hi) in VTX_RANGE.items():
                    ut.bookHist(h, f'{k}_{c}', f'{kind_t}, {stage_t} - DIS in {item}; {c} [cm]; weighted', 200, lo, hi)
                    keylist_hist.append(f'{k}_{c}')
                ut.bookHist(h, f'{k}_xyz', f'{kind_t}, {stage_t} - DIS in {item}; x [cm]; y [cm]; z [cm]',
                            60, *VTX_RANGE['x'], 60, *VTX_RANGE['y'], 60, *VTX_RANGE['z'])

def fill_vtx(kind, stage, region, v, w):
    """v = (x, y, z); fills the 'all' histograms and those of the DIS region (no region -> only 'all')."""
    for item in {'all', region} - {None}:
        k = f'vtx_{kind}_{stage}_{item}'
        h[f'{k}_x'].Fill(v[0], w)
        h[f'{k}_y'].Fill(v[1], w)
        h[f'{k}_z'].Fill(v[2], w)
        h[f'{k}_xyz'].Fill(v[0], v[1], v[2], w)

keylist_hist.append('Massdistr_at_UBT_helium_inside')
keylist_hist.append('Massdistr_at_UBT_helium_outside')
keylist_hist.append('Energy_distribution2')
keylist_colz.append('Dist2WallvsVtx_z')
keylist_colz.append('x-y-IS-SBT')
keylist_hist.append('z-IS-SBT')
keylist_hist.append('z-IS-SBT-after-cuts')


# ---------- functions used for analysis ----------#

# DIS daughters: the MCTracks with mother 0 written last. Before them come the soft particles that the muon
# emitted along its path (also mother 0, but fW = muon weight and start upstream of the DIS).
_dis_cache = (None, None)

def dis_track(event):
    """MCTrack of a DIS daughter of this event: its start is the DIS vertex, its fW the wDIS."""
    global _dis_cache
    entry = event.GetReadEntry()
    if _dis_cache[0] != entry:
        idx = None
        for i in range(len(event.MCTrack) - 1, 0, -1):  # std::vector<ShipMCTrack>, no TClonesArray
            if event.MCTrack[i].GetMotherId() == 0:
                idx = i
                break
        if idx is None:
            raise RuntimeError(f"event {entry}: no MCTrack with mother 0 (no DIS daughters)")
        _dis_cache = (entry, idx)
    return event.MCTrack[_dis_cache[1]]


SIGMA_DIS_MB = 0.006  # placeholder from A. Magnan, only if neither muDIS_xsec nor muDIS_pPythia is valid
xsec_source = Counter()  # events weighted with muDIS_xsec / the formula / the placeholder, printed at the end

def analytical_xsec_mb(p):
    """A. Magnan's fit sigma(p) in mb, p = Pythia beam momentum in GeV/c (replayfilter cross_section: analytical,
    htcondor_submission_scripts/NewMuonDIS/prodWorkflow/README.md)."""
    return 0.0000599 + 0.0002839 * np.log(p / 2) ** 2

def dis_xsec_mb(event):
    """DIS cross section in mb: muDIS_xsec written by the replayfilter (since 261112); for unfiltered disreplay_gen
    files (muDIS_xsec = -1) the same formula from muDIS_pPythia; else the placeholder."""
    xs = getattr(event, 'muDIS_xsec', -1)
    if xs > 0:
        xsec_source['muDIS_xsec'] += 1
        return xs
    p = getattr(event, 'muDIS_pPythia', -1)
    if p > 0:
        xsec_source['formula(muDIS_pPythia)'] += 1
        return analytical_xsec_mb(p)
    xsec_source['placeholder 0.006 mb'] += 1
    return SIGMA_DIS_MB

assert abs(analytical_xsec_mb(229.06) - 0.006441) < 1e-6  # value checked by hand for a 261125 event

# muon weights are per spill for the FULL 2018 sample; only part of it was processed -> scale by sumW_tot / sumW_samples
SUMW_TOT = 3.4428233e+09       # full 2018 sample at 50 cm from the shield exit face = 1 spill (A. Magnan)
SUMW_SAMPLES = None  # sum of the prepareEvents records of all input sim files, set in Main_function (prepare_sumw)

def prepare_sumw(sim_file):
    """{record: sum_weights} of the prepareEvents records in the user info of cbmsim (muDIS_normalization),
    read like A. Magnan's printNormalization.py. 261105: one record per file, 261112 merged: one per original file."""
    f = ROOT.TFile.Open(sim_file)
    meta = f.Get("cbmsim").GetUserInfo().FindObject('muDIS_normalization')
    if not meta:
        f.Close()
        raise RuntimeError(f"{sim_file}: no muDIS_normalization in the user info of cbmsim")
    out = {rec.GetName(): rec.FindObject('sum_weights').GetVal() for rec in meta
           if rec.ClassName() == 'TList' and rec.FindObject('stage').GetTitle() == 'prepareEvents'}
    f.Close()
    return out

def define_muon_weight(event, SHiP_running=15):
    """Event weight for SHiP_running years: wDIS * sigma_DIS * N_A * sumW_tot/sumW_samples * n_spill.

    wDIS = fW of the DIS daughters = w_mu * rho * L / N_DIS, as written by the newMuDIS generator; it already
    contains the muon weight w_mu (MCTrack[0].fW), so w_mu must not be multiplied in again.
    """
    w_DIS = dis_track(event).GetWeight()
    N_a = 6.022e+23
    sigma_DIS = dis_xsec_mb(event) * 1e-27 * N_a  # mb -> cm^2, per mole
    return w_DIS * sigma_DIS * sample_norm(SHiP_running)

def sample_norm(SHiP_running=15):
    """SUMW_TOT/SUMW_SAMPLES * n_spill for SHiP_running years."""
    nPOTinteraction = (2.e+20) * (SHiP_running / 5)
    nPOTinteraction_perspill = 5.e+13
    n_Spill = nPOTinteraction / nPOTinteraction_perspill
    return (SUMW_TOT / SUMW_SAMPLES) * n_Spill

def soft_weight(event, SHiP_running=15):
    """Weight of a pair of soft tracks only: full muon weight w_mu (no sigma, no rho*L).
    shortcut: a muon is copied into 300-800 DIS events, so soft pairs are counted that often (OPEN_QUESTIONS.md #1)."""
    return event.MCTrack[0].GetWeight() * sample_norm(SHiP_running)

def track_origin(event, fit_idx):
    """'dis' / 'soft' / 'unmatched' for a fitted track, from its primary ancestor (MCTrack with mother 0):
    dis if that one starts at the DIS vertex (DIS block), soft otherwise (also the incoming muon MCTrack[0])."""
    mc = event.fitTrack2MC[fit_idx]
    if mc < 0:
        return 'unmatched'
    while event.MCTrack[mc].GetMotherId() > 0:
        mc = event.MCTrack[mc].GetMotherId()
    t, d = event.MCTrack[mc], dis_track(event)
    if mc > 0 and (t.GetStartX(), t.GetStartY(), t.GetStartZ()) == (d.GetStartX(), d.GetStartY(), d.GetStartZ()):
        return 'dis'
    return 'soft'

def pair_origin(event, part):
    o = {track_origin(event, t) for t in part.GetDaughters()}
    return 'dis' if 'dis' in o else 'soft' if o == {'soft'} else 'unmatched'


def dist2InnerWall(part_vtx,sgeo):
    #  dist = 0#X = ROOT.TVector3()
    #X.SetXYZ(vtx_x, vtx_y, vtx_z)
    nsteps = 8
    dalpha = 2*ROOT.TMath.Pi()/nsteps
    minDistance = float("inf")#100 *u.m
    node = sgeo.FindNode(part_vtx.X(), part_vtx.Y(), part_vtx.Z())
    if not node:
        return 0
    for n in range(nsteps):
        alpha = n * dalpha
        sdir  = (ROOT.TMath.Sin(alpha),ROOT.TMath.Cos(alpha),0.)
        node = sgeo.InitTrack(part_vtx.X(), part_vtx.Y(), part_vtx.Z(), sdir[0], sdir[1], sdir[2])
        nxt = sgeo.FindNextBoundary()
        if not nxt:
            continue
        distance = sgeo.GetStep()
        minDistance = min(minDistance, distance)
    return minDistance if minDistance < 100000 else 0

def dist2Entrance(part_vtx, ShipGeo):
    return part_vtx.Z() - ShipGeo.decayVolume.z0

def impact_parameter(part_vtx,part_mom,ShipGeo):
  P = ROOT.TVector3(part_mom.X(),part_mom.Y(),part_mom.Z())
  Pmag=P.Mag()
  target_point = ROOT.TVector3(0, 0, ShipGeo.target.z0) 
  X = part_vtx
  t = 0
  for i in range(3):   t += P(i)/Pmag*(target_point(i)-X(i))
  dist = 0
  for i in range(3):   dist += (target_point(i)-X(i)-t*P(i)/Pmag)**2
  dist = ROOT.TMath.Sqrt(dist)
  return dist

def find_zUBT_xy(event, sgeo, z_UBT=3287):
    mu, dis = event.MCTrack[0], dis_track(event)  # muon start (upstream) and DIS vertex
    f = (z_UBT - mu.GetStartZ()) / (dis.GetStartZ() - mu.GetStartZ())
    return (mu.GetStartX() + f * (dis.GetStartX() - mu.GetStartX()),
            mu.GetStartY() + f * (dis.GetStartY() - mu.GetStartY()))

def fill_SBT_plots(event, sgeo, ShipGeo, part_vtx=None, part_mom=None, weight=1, mass=None, baseName=None):
    # Always fill 'all' histograms
    h['Massdistr_at_UBT_all'].Fill(mass, weight)
    x_UBT, y_UBT = find_zUBT_xy(event, sgeo)
    h['xy_at_UBT_all'].Fill(x_UBT, y_UBT, weight)
    record_xy_weight('xy_at_UBT_all', x_UBT, y_UBT, weight, mass=mass)



    if trackinfo:
        try:
            tid = getattr(event.MCTrack[0], "GetTrackID", lambda: None)()
            startX = event.MCTrack[0].GetStartX()
            startY = event.MCTrack[0].GetStartY()
            startZ = event.MCTrack[0].GetStartZ()
            px = event.MCTrack[0].GetPx()
            py = event.MCTrack[0].GetPy()
            pz = event.MCTrack[0].GetPz()
            cross = getattr(event, 'muDIS_xsec', -1)  # mb, -1 = dummy (placeholder used in the weight)
            w_mu = getattr(event.MCTrack[0], "GetWeight", lambda: None)()
            print(
                f"XY_FILL ALL: TrackID={tid} start=({startX:.2f},{startY:.2f},{startZ:.2f}) "
                f"p=({px:.3f},{py:.3f},{pz:.3f}) x_UBT={x_UBT:.2f} y_UBT={y_UBT:.2f} "
                f"weight={weight} w_mu={w_mu} cross={cross}"
            )
            DISx = dis_track(event).GetStartX()
            DISy = dis_track(event).GetStartY()
            DISz = dis_track(event).GetStartZ()
            print(f"DIS interaction point: {DISx:.4f}, {DISy:.4f}, {DISz:.4f}")
            if part_vtx is not None and part_mom is not None:
                print("impact parameter:", impact_parameter(part_vtx, part_mom, ShipGeo))
        except Exception:
            print("XY_FILL ALL: (failed to print debug info)")

    # Fill region-specific histograms based on DIS interaction point
    #origin_node = sgeo.FindNode(
     #   event.MCTrack[0].GetStartX(), event.MCTrack[0].GetStartY(), event.MCTrack[0].GetStartZ()
    #).GetName()
    #baseName = origin_node.split("_")[0]
    #if baseName[:4] == 'LiSc':
     #   baseName = 'LiSc'
    #if baseName == 'VetoVerticalRib':
     #   baseName = 'VetoLongitRib'

    #region_to_item = {
     #   'DecayVacuum': 'helium',
      #  'LiSc': 'LiSc',
       # 'VetoInnerWall': 'inner_wall',
        #'VetoOuterWall': 'outer_wall',
        #'VetoLongitRib': 'rib',
        #'glass': 'UBT',
    #}
    item = region_label_from_basename(baseName)
    if not item:
        return

    h[f'Massdistr_at_UBT_{item}'].Fill(mass, weight)
    h[f'xy_at_UBT_{item}'].Fill(x_UBT, y_UBT, weight)
    record_xy_weight(f'xy_at_UBT_{item}', x_UBT, y_UBT, weight, mass=mass)
    if item == 'helium':
        inside = (x_UBT >= x0) and (x_UBT <= x1) and (y_UBT >= y0) and (y_UBT <= y1)
        if inside:
            h['Massdistr_at_UBT_helium_inside'].Fill(mass, weight)
        else:
            h['Massdistr_at_UBT_helium_outside'].Fill(mass, weight)

    # --- xyz accumulation (for surviving_xyzplots) ---
    if part_vtx is not None:
        key = f"{item}_pos"   # e.g. 'LiSc_pos', 'helium_pos', etc.
        g = _xyz_ensure(key)
        rx, ry, rz = part_vtx.X(), part_vtx.Y(), part_vtx.Z()
        g['pts']['reco']['zx'][0].append(rz); g['pts']['reco']['zx'][1].append(rx)
        g['pts']['reco']['zy'][0].append(rz); g['pts']['reco']['zy'][1].append(ry)
        g['pts']['reco']['xy'][0].append(rx); g['pts']['reco']['xy'][1].append(ry)

        try:
            IPx = dis_track(event).GetStartX()  # DIS vertex
            IPy = dis_track(event).GetStartY()
            IPz = dis_track(event).GetStartZ()
            g['pts']['ip']['zx'][0].append(IPz); g['pts']['ip']['zx'][1].append(IPx)
            g['pts']['ip']['zy'][0].append(IPz); g['pts']['ip']['zy'][1].append(IPy)
            g['pts']['ip']['xy'][0].append(IPx); g['pts']['ip']['xy'][1].append(IPy)
        except Exception:
            g['has_ip'] = False


def dis_region_basename(event, sgeo):
    node = sgeo.FindNode(dis_track(event).GetStartX(),
                            dis_track(event).GetStartY(),
                            dis_track(event).GetStartZ())
    if not node:
            return None
    return normalise_basename(node.GetName())


def normalise_basename(name):
    """Volume name -> key of lisc_region_map / steel_region_map (one rule set for dis_region_basename and main_analysis)."""
    base = name.split("_")[0]
    if base == 'SteelFrameSide':  # SteelFrameSide_Fkk_R / _L: keep the side
        return base + name[-1]
    if base == 'decay':  # helium volume is 'decay_medium' in FairShip >= 26.x (was 'DecayVacuum')
        return 'DecayVacuum'
    if base[:4] == 'LiSc':
        return 'LiSc'
    if base == 'VetoVerticalRib':
        return 'VetoLongitRib'
    if base[:4] == 'Magn' and base[4:].isdigit():  # muon shield magnets Magn1..Magn7
        return 'Magn'
    return base


def is_in_fiducial(candidate, event, sgeo, ShipGeo):
    """Check if the candidate is within the Fiducial Volume and has hits in all four tracking stations"""

    def tracks_in_fiducial(t1, t2):
        """
        Return True if BOTH daughter tracks (t1, t2) have hits in all
        four straw‐tube stations (1, 2, 3, 4).  Return False otherwise.
        """
        required_stations = {1, 2, 3, 4}

        for track_index in (t1, t2):
            mc_id = event.fitTrack2MC[track_index]
            seen_stations = set()
            for hit in event.strawtubesPoint:
                if hit.GetTrackID() == mc_id:
                    det_id_str = str(hit.GetDetectorID())
                    station = int(det_id_str[0])
                    seen_stations.add(station)
            
            if not required_stations.issubset(seen_stations):
                return False
        return True  # both tracks are fine

    candidate_pos = ROOT.TVector3()
    candidate.GetVertex(candidate_pos)

    if candidate_pos.Z() > ShipGeo.TrackStation1.z:
        return False
    if candidate_pos.Z() < ShipGeo.decayVolume.z0:
        return False

    vertex_node = ROOT.gGeoManager.FindNode(
        candidate_pos.X(), candidate_pos.Y(), candidate_pos.Z()
    )
    vertex_elem = vertex_node.GetVolume().GetName()
    if not vertex_elem.startswith(("DecayVacuum_", "decay_medium")):
        return False

    t1, t2 = candidate.GetDaughter(0), candidate.GetDaughter(1)
    if not tracks_in_fiducial(t1, t2):
        return False
    return True

def has_TD_hit(event, track_index):
    """True if the MC particle of this fitted track has a TimeDetPoint (no MC match -> False)."""
    mc_id = event.fitTrack2MC[track_index]
    return any(p.GetTrackID() == mc_id for p in event.TimeDetPoint)

N_CANDIDATE_CUTS = 7  # cutflow steps 2-8

def step8_ip_cut(vtx, ShipGeo):
    """IP cut of step 8 (cm): 10 for semilep; for dilep --partial_IP_cut if given, else IP(z)."""
    if finalstate != 'dileptonic':
        return 10
    return partial_IP_cut if partial_IP_cut else dileptonic_ip_tresh(vtx, ShipGeo)

def candidate_cuts_passed(event, part, sgeo, ShipGeo):
    """(number of the candidate cuts, steps 2-8, passed in a row, candidate vertex)."""
    vtx = ROOT.TVector3()
    part.GetVertex(vtx)
    mom = ROOT.TLorentzVector()
    part.Momentum(mom)
    d = list(part.GetDaughters())
    d1, d2 = d[0], d[-1]  # only meaningful for 2 daughters, the first cut requires that

    def good(t):
        st = track_fit(event, t)
        return int(round(st.ndf)) > 25 and st.chi2 / st.ndf < 5 and fit_mom_mag(event, t) > 1

    cuts = (
        # 2: the PR 1540 vertex finder makes vertices of any number of tracks and charges, older reco only +- pairs
        lambda: len(d) == 2 and event.RecoTracks[d1].charge() * event.RecoTracks[d2].charge() < 0,
        lambda: good(d1) and good(d2),                              # 3 nDoF>25 & chi2/ndf<5 & p>1GeV
        lambda: has_TD_hit(event, d1) and has_TD_hit(event, d2),    # 4 TD hit
        lambda: part.GetDoca() < 1,                                 # 5 DOCA
        lambda: (dist2InnerWall(vtx, sgeo) > dist2iWall and dist2Entrance(vtx, ShipGeo) > 20
                 and is_in_fiducial(part, event, sgeo, ShipGeo)),   # 6 fiducial
        lambda: impact_parameter(vtx, mom, ShipGeo) < 250,          # 7 IP<250
        lambda: impact_parameter(vtx, mom, ShipGeo) < step8_ip_cut(vtx, ShipGeo),  # 8 IP<10 (semilep) / IP<IP(z) or partial_IP_cut (dilep)
    )
    for n, cut in enumerate(cuts):
        if not cut():
            return n, vtx
    return len(cuts), vtx

CALO_SPECIES = {0: 'e', 1: 'hadron', 2: 'mu'}  # CaloScoringPlanePID::Species, -1 = unknown

def calo_pid_type(event, track_index):
    """Calo PID of a fit track; None if its MC track has no scoring plane hit."""
    mc_id = event.fitTrack2MC[track_index]
    if mc_id < 0:
        return None
    for i, links in enumerate(event.digiCaloScoringPlane2MC):
        if links[0] == mc_id:
            return CALO_SPECIES.get(event.Digi_CaloScoringPlaneHits[i].GetPid())
    return None

def pid_decision(event,candidate):
    """
    PID decision of a two track candidate from the calo PID of its tracks.

    pid_code:   0     = hadronic,
                1     = dileptonic (any leptons),
                1.1   = dileptonic ee,
                1.2   = dileptonic μμ,
                1.3   = dileptonic eμ,         
                2     = semileptonic(any lepton),
                2.1   = semileptonic containing an e,
                2.2   = semileptonic containing a μ,
                3     = at least one track has unknown PID (no calo hit)

    """

    d1_reco = calo_pid_type(event, candidate.GetDaughter(0))
    d2_reco = calo_pid_type(event, candidate.GetDaughter(1))
    if d1_reco is None or d2_reco is None:
        return 3

    # Track 1
    d1_is_lepton = d1_reco in ('e', 'mu')
    d1_is_mu     = (d1_reco == 'mu')
    d1_is_e      = (d1_reco == 'e')

    # Track 2
    d2_is_lepton = d2_reco in ('e', 'mu')
    d2_is_mu     = (d2_reco == 'mu')
    d2_is_e      = (d2_reco == 'e')


    if d1_is_lepton and d2_is_lepton:                       # dileptonic final state
        if d1_is_e and d2_is_e:                             # ee
            return 1.1                          
        if d1_is_mu and d2_is_mu:                           # mu mu 
            return 1.2
        if (d1_is_e and d2_is_mu) or (d1_is_mu and d2_is_e):    # mu e / e mu 
            return 1.3
        return 1

    if d1_is_lepton or d2_is_lepton:                        # semileptonic
        if (d1_is_e or d2_is_e):
            return 2.1
        if (d1_is_mu or d2_is_mu):
            return 2.2
        return 2

    return 0 


def mother_pdg_from_fittrack(event, fit_track_index):
    """Return PDG code of the mother of a fit track's MC match; 0 if unavailable."""
    try:
        mc_index = event.fitTrack2MC[fit_track_index]
    except Exception:
        return 0
    if mc_index < 0:
        return 0
    mc_track = event.MCTrack[mc_index]
    mid = mc_track.GetMotherId()
    if mid < 0:
        return 0
    return event.MCTrack[mid].GetPdgCode()

def UBT_decision(event): # not yet used 
    """Implementation of UBT veto. Simple MC check; no efficiency, no mom. check """
    nHits = 0
    for ahit in event.UpstreamTaggerPoint:
        nHits+=1

    if nHits:
        veto=True  
    else:
        veto=False 
    return veto, nHits

def dileptonic_ip_tresh(part_vtx, ShipGeo):
    z = part_vtx.Z()
    z_entrance = ShipGeo.decayVolume.z0
    z_exit = z_entrance + ShipGeo.decayVolume.length # He balloon ends at z0 + length (8327 cm)
    return -240 / (z_entrance - z_exit) * z + 10 + 240 / (z_entrance - z_exit) * z_entrance

def slice_function(z, ShipGeo):
    '''Returns the y border of the slice at a given z. The slice is defined as |y|<(z-z_{entrance})•25 cm/(z_{exit}-z_{entrance})+15 cm.'''
    z_entrance = ShipGeo.decayVolume.z0
    z_exit = z_entrance + ShipGeo.decayVolume.length
    y_border =(z-z_entrance)*25/(z_exit-z_entrance)+15
    return y_border

def slice_sides_SBT(event, ShipGeo):
    '''Returns true, if the truth IS vertex is in the slice |y|<(z-z_{entrance})•25 cm/(z_{exit}-z_{entrance})+15 cm. Than it is not included.'''
    z = dis_track(event).GetStartZ()
    y = dis_track(event).GetStartY()
    y_border = slice_function(z, ShipGeo)
    if abs(y) <= y_border:
        return True
    else:
        return False 

### veto functions
SBT_EFFICIENCY = 0.99 
#UBTefficiency = 0.9   # Upstream background tagger
random = ROOT.TRandom(13)

def sbt_cell_fired(event, detID, efficiency=SBT_EFFICIENCY):
    """Deterministic live/dead state for SBT cells per event."""
    evt_time_ns = int(event.ShipEventHeader.GetEventTime())
    seed = (evt_time_ns * 131071 + detID) & 0x7FFFFFFF
    ROOT.gRandom.SetSeed(seed)
    return ROOT.gRandom.Rndm() < efficiency
   

def z_SBTcell(Zlayer): # currently not used
    """Return z position of the end of the SBT cell layer in regards to Vessel entrance."""
    thickness_cell1 = 80 # cm
    thickness_cells = 82 #cm
    z_pos =  thickness_cell1 + (Zlayer - 1) * thickness_cells 
    return z_pos


# ---------- track access (ACTS RecoTracks) ----------#
def track_fit(event, idx):
    """TrackInfo (ndf, chi2, mom, ...) of fitted track idx."""
    return track_info(event.RecoTracks[idx], True)

def fit_mom_mag(event, idx):
    mom = track_fit(event, idx).mom
    return mom.Mag() if mom is not None else 0.0

SBT_VOLUMES = ("LiSc", "VetoInnerWall", "VetoOuterWall", "VetoVerticalRib", "VetoLongitRib")

def extrapolateTrackToSBT(event, fitIndex, tol_cm=320.0, back_dist_m=60, n_steps=300, Digi_SBTHits=None):
    """
    Same logic as extrapolateTrackToSBT of MuonBackground/FS_26.10/dis-analysis-git.py (GenFit), for ACTS tracks:
    start at the fitted state at the first measurement (RecoTracks x,y,z / px,py,pz), step backwards in n_steps
    over back_dist_m, stop at the first step inside an SBT volume and take all fired digi hits within tol_cm of it.
    Straight line instead of GenFit's RK: the region between vessel and station 1 is field free (ACTS fieldFreeZ).
    Returns (hits, xs, ys, zs); no SBT volume reached -> no hits.
    """
    fit = track_fit(event, fitIndex)
    if fit.pos is None or fit.mom is None or fit.mom.Mag() == 0:
        return [], [], [], []
    p = ROOT.TVector3(fit.pos)
    step = -fit.mom.Unit() * (back_dist_m * 100 / float(n_steps))
    xs = []; ys = []; zs = []
    predPos = None
    for i in range(n_steps + 1):
        xs.append(p.X()); ys.append(p.Y()); zs.append(p.Z())
        node = ROOT.gGeoManager.FindNode(p.X(), p.Y(), p.Z())
        if node and node.GetName().startswith(SBT_VOLUMES):
            predPos = ROOT.TVector3(p)
            break
        p += step
    if predPos is None:
        return [], xs, ys, zs

    if Digi_SBTHits is None:
        Digi_SBTHits = event.Digi_SBTHits
    hits_in_tol = [hit for hit in Digi_SBTHits
                   if sbt_cell_fired(event, hit.GetDetectorID()) and (hit.GetXYZ() - predPos).Mag() < tol_cm]
    return hits_in_tol, xs, ys, zs


def Digi_Hit_beforeCutSBT(hit, cutSBTDIS, ShipGeo): #maybe this could be changed by using hit.GetXYZ()
    '''Returns True if there is any SBT hit before cutSBTDIS cm from vessel entrance. Then the event cannot be vetoed.'''
    if (hit.GetXYZ().Z() - ShipGeo.decayVolume.z0) <= cutSBTDIS:
        return True # cannot be vetoed if there is no SBT between [0,cutSBTDIS] cm
    else:
        return False



# ---------- analysis ----------#
def main_analysis(event, sgeo, ShipGeo, rescale_fn=None, eventNr=None, counts=None, finalstate=None):
    # ---------- weight calculation ----------#
    # rho*L comes from the root file (wDIS), also for helium
    weight = define_muon_weight(event, SHiP_running=15)
    
    # ---------- material of scattering point ----------#
    origin_node = sgeo.FindNode(dis_track(event).GetStartX(),dis_track(event).GetStartY(),dis_track(event).GetStartZ()).GetName()
    baseName = normalise_basename(origin_node)

    region_label = region_label_from_basename(baseName)
    global _cur_material, _cur_muon
    _cur_material = str(event.muDIS_material)
    mu = event.MCTrack[0]
    _cur_muon = (mu.GetPx(), mu.GetPy(), mu.GetPz(), mu.GetStartX(), mu.GetStartY(), mu.GetStartZ())
    w_soft = soft_weight(event)
    if not region_label:
        unclassified_DIS[baseName] += 1
        mat_not_in_region[_cur_material] += 1

    # ---------- reject non-SBT IS early  ----------# 
    if onlySBTDIS and baseName not in sbt_region_names:
        # skip event entirely if IS did not occur in SBT
        return
    if cutSBTDIS and baseName in sbt_region_names and (dis_track(event).GetStartZ()-ShipGeo.decayVolume.z0) < cutSBTDIS:
        # skip event entirely if IS occurred in the SBT but before cutSBTDIS cm from vessel entrance
        return
    if cutSBTDISiny and baseName in sbt_region_names and slice_sides_SBT(event, ShipGeo):
        # skip event entirely if IS occurred in the "slice" of the SBT
        return

    # ---------- where in X,Y does scatteirng in the SBT happen? ----------#    
    if baseName in sbt_region_names:
        #x_SBT =part_vtx.X()
        #y_SBT = part_vtx.Y() #reco values
        x_DIS = dis_track(event).GetStartX()
        y_DIS = dis_track(event).GetStartY()
        z_DIS = dis_track(event).GetStartZ()
        h['x-y-IS-SBT'].Fill(x_DIS, y_DIS, weight)
        h['z-IS-SBT'].Fill(z_DIS, weight)

    # ---------- apply cuts (step list and indices: selectionsteps_newmudis.py) ----------#
    if region_label:
        w_dis = weight  # weight is overwritten with the selected candidate's weight after step 9
        def count(step, cands=()):
            """cands: (weight, pid class, origin) of the candidates passing this step. Sel/SelRaw: DIS table if one
            of them is not soft-soft (or there are none, step 0), soft table if one is soft-soft. StepTables: one
            entry, with the DIS weight unless all of them are soft-soft."""
            dis = not cands or any(o != 'soft' for _, _, o in cands)
            if dis:
                update_selection_counts(region_label, step, w_dis)
                update_selection_rawcounts(region_label, step)
            if any(o == 'soft' for _, _, o in cands):
                soft_counts[region_label][step] += w_soft
                soft_counts_raw[region_label][step] += 1
                mat_soft_counts[_cur_material][step] += w_soft
                mat_soft_counts_raw[_cur_material][step] += 1
            record_step(step, cands, w_dis if dis else w_soft)

        count(0)  # DIS in region
        d = dis_track(event)
        truth_vtx = (d.GetStartX(), d.GetStartY(), d.GetStartZ())
        if options.steel:
            fill_vtx('truth', 'all', region_label, truth_vtx, weight)
        selected_candidate = selected_vtx = selected_mom = None
        pid_satisfied = False
        if len(event.Particles) > 0:
            infos, n_pass = [], []
            for part in event.Particles:
                h['nDaughters'].Fill(part.GetNDaughters(), weight)
                orig = pair_origin(event, part)
                pid_code = pid_decision(event, part) if part.GetNDaughters() == 2 else -1
                pid = {1: 'lepton-lepton', 2: 'lepton-hadron'}.get(int(pid_code), 'other PID')
                infos.append((w_soft if orig == 'soft' else weight, pid, orig))
                n_passed, vtx = candidate_cuts_passed(event, part, sgeo, ShipGeo)
                n_pass.append(n_passed)
                if options.steel:
                    fill_vtx('reco', 'all', region_label, (vtx.X(), vtx.Y(), vtx.Z()), infos[-1][0])
                if n_passed >= 4:  # reached the fiducial cut: distance to inner wall vs z vertex
                    h['Dist2WallvsVtx_z'].Fill(dis_track(event).GetStartZ(), dist2InnerWall(vtx, sgeo))
            count(1, infos)  # has reco candidate
            # steps 2-8: the event passes a cut if any candidate passes it and all cuts before it
            for step in range(2, 2 + max(n_pass)):
                count(step, [i for i, n in zip(infos, n_pass) if n >= step - 1])

            if n_pass.count(N_CANDIDATE_CUTS) == 1:
                i_sel = n_pass.index(N_CANDIDATE_CUTS)
                sel_info = [infos[i_sel]]
                weight = infos[i_sel][0]  # from here on only this candidate: histograms get its weight
                count(9, sel_info)  # exactly 1 candidate passed steps 2-8 (others may have dropped out earlier)
                selected_candidate = event.Particles[i_sel]
                selected_vtx = ROOT.TVector3()
                selected_candidate.GetVertex(selected_vtx)
                selected_mom = ROOT.TLorentzVector()
                selected_candidate.Momentum(selected_mom)

                pid_code = pid_decision(event, candidate=selected_candidate) # decision from the calo PID
                if not PID:
                    pid_satisfied = True  # PID not activated
                elif finalstate == 'dileptonic':
                    pid_satisfied = int(pid_code) in (1, 3)
                elif finalstate == 'semileptonic':
                    pid_satisfied = int(pid_code) in (2, 3)
                if pid_satisfied:
                    count(10, sel_info)  # incl. final state PID

        #extrapolation veto
        if pid_satisfied:
            Energy = abs(selected_mom.E())
            h[f'Energy_distribution2'].Fill(Energy, weight)
            #SBT Extrapolation veto
            xs, ys, zs, bestHits = [],[],[],[]
            AdvSBT_TagVeto = False
            track_index_first,track_index_last = selected_candidate.GetDaughter(0),selected_candidate.GetDaughter(1)
            #print("Track indices of the two daughter tracks:", track_index_first, track_index_last)

            # --steel: no active SBT, nothing to extrapolate to (bestHits stays empty, step passes)
            for tr in ([] if options.steel else [track_index_first,track_index_last]):
                bestHit,xs_, ys_, zs_= extrapolateTrackToSBT(event,tr)
                xs.append(xs_)
                ys.append(ys_)
                zs.append(zs_)

                if len(bestHit):
                    bestHits.extend(bestHit)

            valid_hits = []
            for hit in bestHits:
                #print ("Best SBT hit position:", hit.GetXYZ().X(), hit.GetXYZ().Y(), hit.GetXYZ().Z())
                #print("slice function return:", slice_function(hit.GetXYZ().Z()))
                if cutSBTDIS and Digi_Hit_beforeCutSBT(hit, cutSBTDIS, ShipGeo): # for every hit we check whether its a hit before cutSBTDIS m -if so, then no veto can be applied
                    continue 
                elif cutSBTDISiny and abs(hit.GetXYZ().Y()) <= slice_function(hit.GetXYZ().Z(), ShipGeo): # the y of the digi hit is in the slice than veto cannot be applied 
                    continue
                valid_hits.append(hit)
            #main veto decision
            for hit in valid_hits:
                ELoss    = hit.GetEloss()
                if SBTVeto is not None and ELoss>= SBTVeto*0.001:
                    AdvSBT_TagVeto=True
            if SBTVeto is not None and AdvSBT_TagVeto:
                print(f"AdvSBT veto applied with threshold {SBTVeto} MeV")
                pass  # veto triggered, do not count
            else:
                count(STEP_VETO, sel_info)  # SBT extrapolation veto passed
                if options.mass_cut and selected_mom.M()<= 0.15:
                    pass  # veto triggered, do not count
                else:
                    if options.steel:  # passed the last applied cut (veto, or mass cut if on)
                        fill_vtx('truth', 'cut', region_label, truth_vtx, weight)
                        fill_vtx('reco', 'cut', region_label, (selected_vtx.X(), selected_vtx.Y(), selected_vtx.Z()), weight)
                    if options.mass_cut:
                        count(STEP_VETO + 1, sel_info)  # potential mass cut passed
                    else:
                        fill_SBT_plots(event, sgeo, ShipGeo, selected_vtx, selected_mom, weight, selected_mom.M(),baseName=baseName)
                        d1 = selected_candidate.GetDaughter(0)
                        d2 = selected_candidate.GetDaughter(1)
                        pdg1 = mother_pdg_from_fittrack(event, d1)
                        pdg2 = mother_pdg_from_fittrack(event, d2)
                        mu_origin_counts.append((region_label, pdg1, pdg2, selected_mom.M()))
                        mu_origin_counts.append((region_label, pdg1, pdg2, selected_mom.M()))
                        if baseName in sbt_region_names:
                            h['z-IS-SBT-after-cuts'].Fill(dis_track(event).GetStartZ(), weight)
                            # build a single multi‑line string instead of printing directly
                            msg = []
                            msg.append(f"DIS in SBT passing cuts - region label: {region_label}\n")
                            msg.append(f"momentum: {selected_mom.Px()} {selected_mom.Py()} "
                                    f"{selected_mom.Pz()} {selected_mom.E()}\n")
                            msg.append(f"vertex position: {selected_vtx.X()} {selected_vtx.Y()} "
                                    f"{selected_vtx.Z()}\n")
                            msg.append(f"Mass: {selected_mom.M()}\n")
                            #print("Best hits in SBT:", bestHits)   # optional
                            for hit in bestHits:
                                msg.append("-- new SBT hit --\n")
                                msg.append(f"E-Loss (in SBT?): {hit.GetEloss()}\n")
                                msg.append(f"Where hit in SBT: {hit.GetXYZ().X()} "
                                        f"{hit.GetXYZ().Y()} {hit.GetXYZ().Z()}\n")
                                msg.append("\n")
                            # keep console output if you still want
                            print(''.join(msg), end='')
                            event_log_lines.append(''.join(msg))


                                    





# ---------- split analysis (--part / --merge, ./prod with ANA_PARTS) ----------#
# A part saves everything the txt tables and xyz plots are made from in state.pkl (histograms: its plots.root);
# --merge adds the parts into the empty accumulators of its own process and then writes the outputs as usual.
XY_DICTS = ('xy_weight_sums', 'xy_weight_inside', 'xy_weight_outside', 'xy_weight_counts',
            'xy_weight_inside_counts', 'xy_weight_outside_counts', 'xy_weight_outside_masses')

def dump_state(path, n_files, exception_issues):
    state = {
        'SUMW_SAMPLES': SUMW_SAMPLES, 'n_files': n_files,
        'counts': counts, 'counts_raw': counts_raw,
        'mat_counts': dict(mat_counts), 'mat_counts_raw': dict(mat_counts_raw),  # defaultdict(lambda) does not pickle
        'soft_counts': dict(soft_counts), 'soft_counts_raw': dict(soft_counts_raw),
        'mat_soft_counts': dict(mat_soft_counts), 'mat_soft_counts_raw': dict(mat_soft_counts_raw),
        'mat_not_in_region': mat_not_in_region, 'step_tab': step_tab,
        'xy': {name: dict(getattr(selectionsteps, name)) for name in XY_DICTS},
        'mu_origin_counts': mu_origin_counts, 'event_log_lines': event_log_lines, 'xyz_groups': xyz_groups,
        'xsec_source': xsec_source, 'unclassified_DIS': unclassified_DIS,
        'exception_issues': {k: str(v) for k, v in exception_issues.items()},
    }
    with open(path, 'wb') as fh:
        pickle.dump(state, fh)
    print(f"State of part {options.part} to {path}")

def _add_rows(table, part):
    for k, row in part.items():
        table[k] = [a + b for a, b in zip(table.get(k, [0] * len(row)), row)]

def merge_parts(base):
    """Add the parts in <base>/parts/<i>/ into this process' accumulators and h. Returns the exception issues."""
    global SUMW_SAMPLES
    dirs = [os.path.join(base, 'parts', str(i)) for i in range(options.nparts)]
    missing = [d for d in dirs if not os.path.exists(os.path.join(d, 'state.pkl'))]
    if missing:
        raise RuntimeError(f"{len(missing)} of {options.nparts} parts have no state.pkl (yet), e.g. {missing[:3]}")
    issues, n_files = {}, 0
    for d in dirs:
        with open(os.path.join(d, 'state.pkl'), 'rb') as fh:
            s = pickle.load(fh)
        if SUMW_SAMPLES is None:
            SUMW_SAMPLES = s['SUMW_SAMPLES']
        if s['SUMW_SAMPLES'] != SUMW_SAMPLES:  # all parts must be weighted with the SUMW of all files
            raise RuntimeError(f"{d}: SUMW_SAMPLES {s['SUMW_SAMPLES']} != {SUMW_SAMPLES} of part 0")
        n_files += s['n_files']
        for table, key in ((counts, 'counts'), (counts_raw, 'counts_raw'), (mat_counts, 'mat_counts'), (mat_counts_raw, 'mat_counts_raw'),
                           (soft_counts, 'soft_counts'), (soft_counts_raw, 'soft_counts_raw'),
                           (mat_soft_counts, 'mat_soft_counts'), (mat_soft_counts_raw, 'mat_soft_counts_raw')):
            _add_rows(table, s[key])
        for acc, key in ((mat_not_in_region, 'mat_not_in_region'), (xsec_source, 'xsec_source'), (unclassified_DIS, 'unclassified_DIS')):
            acc.update(s[key])
        for key, c in s['step_tab'].items():
            m = step_tab.setdefault(key, _new_cell())
            for k in ('ev', 'ev_w', 'ev_w2', 'pairs', 'pair_w', 'pair_w2'):
                m[k] += c[k]
            m['mu'] |= c['mu']  # distinct input muons: union, not sum
            m['pid'].update(c['pid'])
            m['orig'].update(c['orig'])
        for name, part in s['xy'].items():
            acc = getattr(selectionsteps, name)
            for k, v in part.items():
                acc[k] += v  # numbers add, the outside mass lists are joined
        mu_origin_counts.extend(s['mu_origin_counts'])
        event_log_lines.extend(s['event_log_lines'])
        for key, g in s['xyz_groups'].items():
            if key not in xyz_groups:
                xyz_groups[key] = g
                continue
            m = xyz_groups[key]
            for kind, planes in g['pts'].items():
                for plane, (xs, ys) in planes.items():
                    m['pts'][kind][plane][0] += xs
                    m['pts'][kind][plane][1] += ys
            m['has_ip'] = m['has_ip'] and g['has_ip']
            m['files'] |= g['files']
        issues.update(s['exception_issues'])
        # histograms: the booked ones are still empty, add those of the part (same objects writeHists writes)
        f = ROOT.TFile.Open(os.path.join(d, 'plots.root'))
        if not f or f.IsZombie():
            raise RuntimeError(f"cannot open {d}/plots.root")
        for key, hist in h.items():
            if not hasattr(hist, 'Class') or not any(t in hist.Class().GetName() for t in ('TH', 'TP')):
                continue
            o = f.Get(hist.GetName())
            if not o:
                raise RuntimeError(f"{d}/plots.root has no {hist.GetName()}")
            hist.Add(o)
        f.Close()
    print(f"Merged {options.nparts} parts ({n_files} sim files) from {base}/parts, SUMW_SAMPLES = {SUMW_SAMPLES:.10g}")
    return issues

def Main_function():
    global h
    
    files = 0
    f = None
    fgeo = None
    sgeo = None
    exception_issues = {}
    
    # Create list of paths to process
    paths_to_process = []
    if options.paths:
        # allow comma or semicolon separated lists, strip whitespace, drop empty entries
        raw_paths = [p.strip() for p in options.paths.replace(';', ',').split(',')]
        paths_to_process.extend([p for p in raw_paths if p])
    if options.path:
        if options.path.strip():
            paths_to_process.append(options.path.strip())

    # groups of (base folder, reco files): from --filelist as given, from --paths every X_rec.root below the folder.
    # The sim file X.root and the geometry geo_X.root must lie next to each reco file.
    groups = []
    if options.filelist:
        with open(options.filelist) as fl:
            listed = [l.strip() for l in fl if l.strip() and not l.startswith('#')]
        if listed:
            groups.append((os.path.commonpath([os.path.dirname(p) for p in listed]), listed))
        print(f"{len(listed)} reco files from {options.filelist}")
    for current_path in paths_to_process:
        if not os.path.isdir(current_path):
            print(f"Warning: path does not exist or is not a directory: '{current_path}'. Skipping.")
            continue
        groups.append((current_path, sorted(glob.glob(os.path.join(current_path, '**', '*_rec.root'), recursive=True))))

    if not groups:
        print("No input provided. Use --filelist, --path or --paths.")
        return

    # reco files per sim file: X_rec.root belongs to X.root, the chunks X_chunk<first>_rec.root (./prod with CHUNK) too,
    # sorted by first event. ship_reco_sim of a chunk starts at entry 0 = sim entry <first>.
    sim_groups = []
    for current_path, reco_files in groups:
        by_sim = {}
        for reco_file in reco_files:
            m = re.match(r'(.*)_chunk(\d+)_rec\.root$', reco_file)
            sim_file = (m.group(1) if m else reco_file[:-len('_rec.root')]) + '.root'
            by_sim.setdefault(sim_file, []).append((int(m.group(2)) if m else 0, reco_file))
        sim_groups += [(current_path, s, sorted(c)) for s, c in sorted(by_sim.items())]

    # muon weights: sum of the prepareEvents records of all sim files (record ids are unique, a file is counted once)
    global SUMW_SAMPLES
    if options.merge:  # no event loop: only the geometry (for the layout), then add up the parts
        sim_file = sim_groups[0][1]
        fgeo = ROOT.TFile.Open(os.path.join(os.path.dirname(sim_file), 'geo_' + os.path.basename(sim_file).removeprefix('sim_')))
        sgeo = fgeo["FAIRGeom"]
        exception_issues = merge_parts(os.path.join(directory, tag + options_tag))
        sim_groups = []
    else:
        records = {}
        for _, sim_file, _ in sim_groups:
            if os.path.exists(sim_file):
                records.update(prepare_sumw(sim_file))
        if not records:
            print("No prepareEvents normalisation records in the sim files, cannot weight.")
            return
        SUMW_SAMPLES = sum(records.values())
        print(f"SUMW_SAMPLES = {SUMW_SAMPLES:.10g} from {len(records)} prepareEvents records "
              f"(SUMW_TOT/SUMW_SAMPLES = {SUMW_TOT / SUMW_SAMPLES:.6g})")
        if options.part is not None:  # after SUMW_SAMPLES, so every part is weighted with that of all files
            sim_groups = sim_groups[options.part::options.nparts]
            print(f"Part {options.part} of {options.nparts}: {len(sim_groups)} sim files")

    global _dis_cache
    for current_path, sim_file, chunks in sim_groups:
            reco_file = chunks[0][1]
            jobDir = os.path.relpath(os.path.dirname(reco_file), current_path)
            f = None
            try:
                geo_file = os.path.join(os.path.dirname(sim_file), 'geo_' + os.path.basename(sim_file).removeprefix('sim_'))
                if not os.path.exists(sim_file):
                    print(f'Missing sim file {sim_file}, skipping.')
                    continue

                # MC truth (MCTrack, vetoPoint, ...) lives in the sim file, reco output
                # (Particles, RecoTracks, ...) in ship_reco_sim of the reco file(s) -> attach as friend, chunks as a chain
                reco_chain = ROOT.TChain("ship_reco_sim")
                for first, rf in chunks:
                    if first != reco_chain.GetEntries():  # a missing chunk would shift every later event
                        if options.testing_code:  # test while reco runs: only the chunks without gap from event 0
                            break
                        raise RuntimeError(f"{rf} starts at event {first}, but the chunks before it end at {reco_chain.GetEntries()}")
                    reco_chain.Add(rf)
                f = ROOT.TFile.Open(sim_file)
                tree = f.Get("cbmsim")
                tree.AddFriend(reco_chain)
                n_reco = reco_chain.GetEntries()
                if n_reco != tree.GetEntries() and not options.testing_code:
                    raise RuntimeError(f"{sim_file}: {tree.GetEntries()} sim events, but {n_reco} reco events in {len(chunks)} reco file(s)")
                _dis_cache = (None, None)  # entry numbers start again at 0 in every file

                if not uses_acts(tree):
                    raise RuntimeError(f"{reco_file} has no RecoTracks: this script only reads ACTS reco (--trackFitter acts)")
                if not sgeo:  # all files of a production share one geometry, load it once and keep it open
                    fgeo = ROOT.TFile.Open(geo_file)
                    ShipGeo = load_from_root_file(fgeo, "ShipGeo")
                    print(f'ShipGeo loaded from {geo_file}')
                    sgeo = fgeo["FAIRGeom"]

                if options.testing_code and files > 200:
                    break

                print(files, jobDir)
                files += 1

                for eventNr in range(n_reco):
                    tree.GetEntry(eventNr)
                    event = tree
                    try:
                        main_analysis(event, sgeo, ShipGeo, finalstate=finalstate)
                    except Exception as e:
                        print(f'Except called for (Reason :{e})')
                        exception_issues[jobDir] = e
                        continue

                f.Close()

            except Exception as e:
                if f:
                    f.Close()
                print(f'Except called for (Reason :{e})')
                exception_issues[jobDir] = e
                continue
    if exception_issues:
        print(f"{len(exception_issues)} files with exceptions:", {k: str(v) for k, v in exception_issues.items()})

    # ... rest of existing code for saving histograms & tables...
    outdir = os.path.join(directory, tag + options_tag)
    if options.part is not None:
        outdir = os.path.join(outdir, 'parts', str(options.part))
    os.makedirs(outdir, exist_ok=True)
    output_base = os.path.join(outdir, '')  # ergibt outdir + '/' als Präfix
    # detector layout from the geometry: z start/end of every component as text, and for the xyz plots
    layout = xyzplots.read_layout(sgeo) if sgeo else None
    if layout:
        xyzplots.write_layout_txt(layout, output_base + 'detector_layout.txt')
    persist_xy_weight_sums(output_base)
    persist_selection_table(output_base)
    persist_mu_origin_counts(output_base)
    persist_SBT_stats(output_base)
    persist_selection_rawtable(output_base)
    persist_soft_tables(output_base)  # after Sel.txt/SelRaw.txt: appended below the DIS table
    persist_material_tables(output_base)
    persist_step_tables(output_base)
    ut.writeHists(h, output_base + 'plots.root')
    print(f"Histograms saved to {output_base + 'plots.root'}")
    # Generate xyz scatter plots (a part only saves the points, the merge draws them)
    if xyz_groups and layout and options.part is None:
        print("Generating xyz position plots...")
        xyzplots.generate_plots_from_data(
        xyz_groups,
        outdir_name=f"plots_{options_tag}",
        layout=layout,
        mass_cut=options.mass_cut,
        sbt_veto=SBTVeto,
        test=options.testing_code
    )
    print("DIS cross section used for the weights:", dict(xsec_source))
    if unclassified_DIS:
        print("DIS events in no region (not in the cutflow):", unclassified_DIS.most_common())
    for key in keylist_hist:
        h[key].SetOption('HIST')
    for key in keylist_colz:
        h[key].SetOption('COLZ')
    ut.writeHists(h, output_base + 'plots.root')
    if options.part is not None:  # last: the merge takes a part with state.pkl as finished
        dump_state(output_base + 'state.pkl', files, exception_issues)
    print('done')

# ---------- run analysis ----------#

Main_function()

