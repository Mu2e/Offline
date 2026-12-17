# Configuring joint helix seeding

Include `Offline/TrkPatRec/fcl/jointFinderProfiles.fcl` with the job prologs.
Each profile supplies search settings. Bind its three inputs to producers scheduled
in the job. For example, after configuring the conversion trigger time clusters:

```fhicl
physics.producers.NewSeeds: {
  @table::JointRun1AOnline
  rawHits: TrigMakeSH
  clusterHits: TrigMakeSH
  timeClusters: SharedRawTC
}
```

Time clusters store indices into `clusterHits`. For clusters from
`MergeTimeClusterHits`, use the raw straw collection for both hit inputs.
For a direct panel input, specify the exact panel collection used to build
the time clusters. The finder checks its product identity and rejects
ambiguous panel parents, invalid indices and inconsistent raw straw parents.

`qMin`, `qMax` (rad/mm), and `frequencies` define the winding grid per sign.
`targetMinPitch` and `targetMaxPitch` (mm/rad) define eligibility for the target
bank. With `pruneWindings` enabled, the fit normally examines neighborhoods of
two quick-score peaks. Across a gap of `fullScanGapStations` empty stations
between measurements, it tries the whole grid. The decision uses measured
station occupancy in each cluster and requires no assumption about which
electronics are disabled.

`findMultipleHelices` enables a second search on unused straws. Both searches
share the ordinary `maxSeedsPerCluster` limit. With `viableOutputOnly` enabled,
each proposed seed must pass the same output quality cuts. The protected
collection holds alternative fits and has its own limit and quality switch.

A second seed must have straws incompatible with the first helix and its winding
alternative. The two seeds must also cross at least `minSeparatedStations`
stations with distinguishable positions in a shared plane.

When ordinary seeds overlap, a seed with at least `outputSupportHits` hits or
a compatible calorimeter match takes priority. Within each group the finder
prefers more hits, then lower fit chi-square. A short, unmatched seed can
still survive if it does not compete with a better one. The optional output
quality cuts apply separately.

After overlap removal, ordinary seeds from any time cluster that claim the
same calorimeter cluster compete for it. The closest compatible extrapolation
wins. If none is compatible, the strongest straw seed keeps the cluster.
Other seeds receive straw-only time clusters. When `viableOutputOnly` is
enabled, a seed that needs the calorimeter to pass the hit requirement is
dropped if it loses that cluster. Protected alternatives remain independent.

`aliasMinMomentum` specifies which original seeds are checked for a different
turn count. The harmonic, each offset starting value and the final competing
fit must all lie between `aliasQMin` and `aliasQMax` in absolute winding rate.

## Regression checks

From a built Mu2e Muse work area with Production and the trigger configuration
available, run the following on an MDC2025be_best_v2_0 antiproton-mixed digi file.

```bash
bash Offline/TrkPatRec/test/runJointSeedChecks.sh "$input"
```

The synthetic test puts an alternate winding just outside the allowed range.
It repeats the fit with a wider range to check that a legitimate competitor
can still reject the seed. It exercises both winding signs.

The event test compares the original straw pulses with and without the
second search. It checks zero and one seed limits, unique calorimeter
ownership, and the second seed's quality. A sample without a detached seed
or a passing first seed alongside a short second one fails the coverage
check. Build products stay in the Muse test directory.
