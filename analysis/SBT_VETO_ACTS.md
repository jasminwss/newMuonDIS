# SBT extrapolation veto: GenFit vs ACTS

As of 2026-12-01. Compares `extrapolateTrackToSBT` in `dis-analysis-newmudis.py` (ACTS tracks, straight line) with
`extrapolateTrackToSBT` in `MuonBackground/FS_26.10/dis-analysis-git.py` (GenFit tracks, RK with field), and
describes how the ACTS version could propagate through the magnetic field.

## Current state

| | GenFit (`dis-analysis-git.py:830`) | ACTS (`dis-analysis-newmudis.py:864`) |
|---|---|---|
| Track | `event.FitTracks[i]` | `event.RecoTracks[i]` (read via `track_fit` / `shipTrackAccess.track_info`) |
| Start state | `getFittedState(0)`: GenFit state at the first measurement | ACTS parameters at the first measurement (`referenceSurfaceStrategy = first`, `ActsStrawTracker.cxx:506`) |
| Fit quality | skip if `not isFitConverged()` or `ndf <= 0` | none: only converged ACTS fits are stored, `ndf` is not checked |
| Propagation | `RKTrackRep.extrapolateToPoint`, with field and material effects | straight line, no field, no material |
| Step direction | updated every step from the propagated momentum (follows a curved track) | fixed, `−p̂` of the start state |
| Particle hypothesis | `fstate.getPDG()` (charge and mass from the fit) | not needed for a straight line |
| Range | 60 m backwards in 300 steps (20 cm) | same |
| SBT entry | first step whose node starts with `LiSc`, `VetoInnerWall`, `VetoOuterWall`, `VetoVerticalRib`, `VetoLongitRib` | same (`SBT_VOLUMES`), via `gGeoManager.FindNode` |
| Extrapolation failure | exception ends the loop, no hits | cannot fail |
| No SBT volume reached | no hits; one more `extrapolateToPoint` to the boundary, but its result is not used | no hits |
| Hit matching | all fired digi hits within 320 cm (3D) of the entry point | same |
| Cell efficiency | 99 % per cell (`sbt_cell_fired`), applied before the distance cut | same |
| Trajectory output | `xs/ys/zs` | same |
| Veto decision (`SBTVeto`, `cutSBTDIS`, `cutSBTDISiny`) | in the caller, unchanged | same |

So the only physical differences are the propagation (field and material) and the missing fit-quality check. Between
the decay vessel and station 1 the field should be small (the spectrometer magnet sits between T2 and T3, and the
ACTS reco itself looks for a field-free z there, `fieldFreeZ`, `ActsStrawTracker.cxx:246`). This has **not** been
checked in the field map.

Analysis results from before 2026-12-01 used an older ACTS version (`extrapolateTrackToSBT_acts`) without any
extrapolation: it took the single closest SBT hit from the reco branch `VetoHitOnTrack` (`calculateSBTDOCA` in
`strawReco.py`, xy distance in the z plane of each hit). That vetoed less: one hit per track instead of all hits in
the tolerance, a dead closest cell meant no veto, and hits in both directions along the track could match.

## Why there is no ACTS propagation in the analysis

The ACTS propagator with field lives in `ActsStrawTracker`, which only exists during reco and keeps the tracks in
memory. The reco file only stores position, momentum, charge and covariance per track. The analysis therefore has no
ACTS extrapolator. GenFit is still loaded in FairShip_pr1540 (`shipRoot_conf`), so its RK propagator can be used
instead, seeded with the ACTS state.

## Plan: RK propagation with field

1. **Set up the field once per geometry**, copying `initial_AnalysisContext` from `dis-analysis-git.py:752`:
   - field map from the geofile (`ShipGeo.Bfield.fieldMap`), with a warning and fallback if it is missing;
   - `os.environ['VMCWORKDIR'] = $FAIRSHIP`, so the relative map path resolves;
   - `ShipGeo.EmuMagnet = AttrDict({'MagneticField': False})` if missing (`addVMCFields` needs it; import `AttrDict`
     from `ShipGeoConfig`);
   - `geomGeant4.addVMCFields(ShipGeo, '', True, withVirtualMC=False)`;
   - `genfit.TGeoMaterialInterface` → `MaterialEffects.init`, with `ROOT.SetOwnership(geoMat, False)` (otherwise a
     segfault in `MaterialEffects::stepper`);
   - `genfit.FairShipFields` with the global field → `FieldManager.init`.

   Call it where the geofile is loaded (`if not sgeo:` block, `dis-analysis-newmudis.py` around line 1168). Every file
   of a production shares one geometry, so once per job is enough.

2. **Seed an `RKTrackRep` from the ACTS track** in `extrapolateTrackToSBT`:
   ```python
   fit = track_fit(event, fitIndex)
   charge = event.RecoTracks[fitIndex].charge()
   rep = ROOT.genfit.RKTrackRep(-13 * charge)   # muon hypothesis; the sign sets the bending direction
   state = ROOT.genfit.StateOnPlane(rep)
   rep.setPosMom(state, fit.pos, fit.mom)
   ```
   Then run the GenFit loop unchanged: step `ds = −20 cm` along `state.getMom().Unit()`, `extrapolateToPoint(state,
   target, False)`, `FindNode` at every step, stop at the first SBT volume, catch exceptions. Hit matching stays as it
   is now. The mass hypothesis only changes the energy loss; the charge sign matters for the bending.

3. **Optionally add the fit-quality check** `fit.ndf > 0`, to match GenFit.

4. **Validate before switching:** on a test sample (`./prod <prod> ana --test`), run straight line and RK side by side
   and compare the entry points (Δx, Δy, Δz) and the veto decisions per event. If they agree, the straight line is
   enough and RK only costs time.

Effort: about 30 extra lines. Costs: clearly slower than the straight line (RK steps with material lookups), a
dependency on `geomGeant4` and the field map in the job, and the known segfault trap in the GenFit setup.

## Not checked

- The size of the residual field between the decay vessel and station 1 (field map not inspected).
- How often the straight line and RK disagree on the veto decision.
- Whether `-13 * charge` is the right hypothesis for every daughter (pions, electrons): it only affects energy loss.
