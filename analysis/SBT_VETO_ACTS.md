# SBT extrapolation veto with ACTS tracks: known problems

As of 2026-11-22. Concerns `extrapolateTrackToSBT_acts` in `dis-analysis-newmudis.py`, which replaced the GenFit
function `extrapolateTrackToSBT` when the analysis became ACTS-only.

## How the two versions work

**Old (GenFit, computed in the analysis):**
1. Propagate the track with GenFit RK **backwards** from its first fitted state, up to 60 m in 300 steps.
2. Stop at the first entry into an SBT volume (`LiSc`, `VetoInnerWall`, `VetoOuterWall`, ribs): the entry point.
3. Collect **all** fired SBT digi hits within 320 cm (3D) of the entry point.
4. Veto if **any** of them has Eloss above the threshold.

**New (ACTS, read from the reco output):** uses the `VetoHitOnTrack` branch, filled by `calculateSBTDOCA`
(`FairShip/python/strawReco.py`):
1. In reco, the track is propagated with ACTS to the constant-z plane of **every** SBT hit, and the xy distance in
   that plane is computed (`ActsStrawTracker::DistanceToHit`).
2. Only the **single closest** hit per track is stored (entry k belongs to `goodTracks[k]`).
3. The analysis uses this hit if it is closer than 320 cm and the cell fired (99 % cell efficiency, `sbt_cell_fired`).

## Problems

| # | Problem | Old | New | Effect |
|---|---|---|---|---|
| 1 | Hits per track | all within tolerance | exactly one | If the closest hit has low Eloss but a neighbouring cell is above threshold, the event is **not** vetoed |
| 2 | Dead cell (1 %) | other hits can still veto | no veto at all for this track | fewer vetoes |
| 3 | Direction | backwards (upstream) only | any z plane, both directions | the closest hit can be one the track never crossed |
| 4 | Distance | 3D to the SBT entry point | xy in the z plane of the hit | not comparable; 320 cm is very loose for both (one SBT cell is ~80 cm long) |
| 5 | Tracks | every daughter | only tracks in `goodTracks` | a daughter not in `goodTracks` has no veto hit |
| 6 | Propagation | GenFit RK with field | ACTS with field | new is better here |
| 7 | Trajectory output | `xs/ys/zs` filled | empty | trajectory plots of the veto are no longer possible |

Overall the new version vetoes **less**: more background events survive the SBT veto. This is conservative, but
the veto efficiency is not comparable with earlier (GenFit) results.

## Proposed solution

Rebuild the old logic in the analysis, without GenFit:

1. Take position and momentum of the ACTS track at its reference point (`track_info(event.RecoTracks[i], True).pos/.mom`).
2. Go **backwards along a straight line**. Between the decay volume and T1 there is practically no magnetic field
   (the spectrometer magnet sits between T2 and T3), so a straight line is a good approximation.
3. Find the first entry into an SBT volume with the TGeo navigator (`FindNode` along the line, as in the old
   version), and fill `xs/ys/zs` on the way.
4. Collect **all** fired `Digi_SBTHits` within the tolerance of the entry point (3D, as before).
5. Keep the rest of the veto unchanged (`valid_hits`, `cutSBTDIS`, `cutSBTDISiny`, `SBTVeto` threshold).

About 20 lines; `extrapolateTrackToSBT_acts` keeps its interface `(hits, xs, ys, zs)`.

Also worth doing:
- **Revisit the tolerance:** 320 cm is four SBT cell lengths. Check the distribution of the distance between the
  entry point and the closest fired hit for DIS events in the SBT before choosing a value.
- **Cross-check:** for a test sample, count vetoed events with the new straight-line version and with
  `VetoHitOnTrack`, and look at the events where they disagree.

## Not checked

- That the field before T1 is negligible: concluded from the geometry, not checked in the field map.
- Where exactly the ACTS reference point of `RecoTrack` lies (first measurement or perigee). If it is far
  downstream, the straight line becomes longer and less accurate.
