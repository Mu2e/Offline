# Run 1A joint helix seeding

The joint finder fits a circle and a winding rate to straw hits from one time group. `MixedCaloJointFinder` first scores 11 winding rates and refines candidates near two peaks. If enough unused hits remain, the ordinary Online and Offline profiles can form a second track. When two candidates compete for one calorimeter cluster, the closest compatible helix gets that measurement.

Both art module names use the same implementation in `TrkPatRec/src/JointHelixProducer.cc`. The `MixedCaloJointFinder` name always declares the `mixedStrawClusters` product. The `JointHelixFinder` name declares it when the second-track search is enabled. The job profile selects the winding search.

The antiproton profile searches hits left over from the first helix when `findMultipleHelices` is enabled. Archived configurations may specify `fitMixedPair: false`. The separate experimental simultaneous fit was retired. Jobs that explicitly request it report a configuration error.

## Selecting a profile

Include the following file with the job's other prologs.

```fhicl
#include "Offline/TrkPatRec/fcl/jointFinderProfiles.fcl"
```

Assign the profile under the producer label the path already consumes. For example, in a menu that prepares `SharedRawTC` and schedules `NewSeeds`:

```fhicl
physics.producers.NewSeeds: @local::JointRun1AOnline
```

Make this assignment before taking any downstream FHiCL copies of that producer. The profiles configure a producer. The enclosing job supplies its inputs, schedules it, and wires its outputs to the appropriate filters or track fitter.

| Profile | Straw hits | Time groups | Maximum transverse / total momentum (MeV/c) | Search remaining hits for a second track |
| --- | --- | --- | --- | --- |
| `JointRun1AOnline` | `TrigMakeSH` | `SharedRawTC` | 250 / 400 | Yes |
| `JointRun1AProton` | `TrigMakeSH` | `ProtonRawTC` | 300 / 800 | No |
| `JointRun1AOffline` | `makeSH` | `IndGroups` | 140 / 400 | Yes |

The three profiles share seven overrides. Four choose the search mode, fallback grid, number of starting guesses and early hit-support check. Three configure the additional calorimeter-supported seed collection. Six fields specify each profile's input collections, momentum coverage and second-track behavior. The remaining values come from `TrkPatRec/fcl/jointHelixParameters.fcl`, shared with the fixed-grid finder. Custom finder tables should inherit a complete profile or include this file and set their three input collections. Use `fhicl-dump -c job.fcl -o job.dump.fcl` to inspect the values selected by a job.

## Passing a joint seed to KinKal

In `HelixFilter`, each helicity selection can specify a `strawCuts` table. Include `Offline/TrkFilters/fcl/jointStrawCuts.fcl` inside this table before overriding individual cuts. With this table, the filter scores the individual straws in place of the stored transverse and longitudinal fit scores. For example, `strawCuts.minHitsWithoutCalo: 11` requires a matching calorimeter cluster for a seed with fewer than 11 non-outlier hits. Omitting the table selects the standard helix cuts.

In the conversion paths, `TriggerInfoToCollections.triggerInfoName` identifies the helix filter and `copyHelicesFrom` names its input seed collection. KinKal receives one copy of each passing seed in filter order, with the original hit and time-cluster references. Jobs that omit `copyHelicesFrom` retain the standard pointer collections.

## Choosing an Offline fit

`ConversionFitGroups` groups fits that share straw hits. For each charge, `TrackResolution` applies the cuts in its optional `ConversionSelection` table and keeps the passing fit with the most active straw hits. Ties go to the first configured input collection, then the earliest fit in that collection. Groups with no passing fit contribute no conversion candidate. Without the table, the module uses its usual fit-consistency ranking and optional calorimeter preference.

## Tuning and validation

1. Keep the 11-rate scan and the two-peak selection fixed. Start from the profiles above. Hold Offline fixed while testing an Online change. Compare December APR and the current joint profile on the same input events, conditions, trigger menu and prescales.
2. Start with seven runs: the reference configuration plus one lower and one higher value for each setting below. Then test the four low/high combinations of the two most influential settings. Reserve independent files for confirmation.

   | Setting | What it controls | Low / current / high |
   | --- | --- | --- |
   | `quadSubsets` | Four-hit starting guesses per winding rate | 8 / 12 / 16 |
   | `inlierQ` | Largest hit residual χ² admitted on the fitted seed | 7 / 9 / 12 |
   | `perFrequency` | Starting guesses per winding rate retained for refinement | 1 / 2 / 3 |

3. Count truth-matched electron and positron events once after trigger and Offline selection. Track the momentum-window acceptance, the tracker-front residual core within 250 keV/c, and the tails. Check the flat momentum samples, returning and single-leg cosmics, both muon directions, absorber electrons above and below threshold, and genuine two-daughter antiproton triggers. Count duplicate and single-particle double triggers. Check dedicated protons separately.
4. On unbiased crossings, measure both the priority-path rate and the incremental full-menu rate at each beam intensity. Measure algorithm time on all events, including fast rejections. Report the mean, p95, p99 and fraction above 2 ms.
5. Among configurations that meet the agreed rate, timing and calibration requirements, compare expected limits using the same signal and weighted background spectra in both channels. Minimize the larger of the two channel limits relative to its December APR reference. Keep paired differences and their uncertainties, and prefer the faster option when the difference is unresolved. A window-yield comparison is provisional until background statistics support the sensitivity calculation.

## Standalone helix filter

In the December reference menu, `apr_Hlx_30` and `apr_Hlx_50` share `AprHlx50HSFilter`. For a menu already running the joint finder on those paths, include this fragment after the filter definitions and joint path wiring.

```fhicl
#include "mu2e-trig-config/core/standalone16.fcl"
```

It requires 16 straw hits for either winding sign and sets the positive-helicity seed momentum threshold to 35 MeV/c. Negative helicity uses the menu setting (30 MeV/c in the December reference). For the stock APR comparison, omit this fragment. Verify the resolved job with `fhicl-dump -c job.fcl -o job.dump.fcl`. Both standalone paths should schedule `NewSeeds` before `AprHlx50HSFilter`, and the filter should read `NewSeeds`. The fragment sets cuts on the configured input collection.

At the previous 50 MeV/c positive-helicity threshold, the independent 1,200-event samples per charge gave 235 → 421 matched positrons and 458 → 634 matched electrons when the straw-hit minimum was lowered from 20 to 16. December APR accepted 378 and 571. Of 16,000 unbiased crossings, the change added 16 standalone accepts and one event to the reference physics-menu OR. This menu excludes the luminosity stream. A deployed rate estimate needs the deployment prescales and a larger unbiased sample.

On the same 8,000 unbiased crossings, the standalone paths accepted 511 with December APR, 21 with joint seeds at 50 MeV/c, and 61 with joint seeds at 35 MeV/c. Of 384 true 30–50 MeV/c absorber electrons, their firing seeds matched 56, 0, and 23 respectively. The two paths shared a filter and both had prescale one in this test.

To test an additional downstream absorber calibration path, include either `mu2e-trig-config/core/jointIpaCalibration.fcl` (reuse ordinary joint seeds) or `mu2e-trig-config/core/jointIpaWideCalibration.fcl` (run a wider winding search with a 50 MeV/c fit limit). Choose one after the joint menu is built.
