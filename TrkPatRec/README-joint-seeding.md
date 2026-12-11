# Configuring joint helix seeding

Include `Offline/TrkPatRec/fcl/jointFinderProfiles.fcl` and assign the chosen
profile to the producer label used by the path, for example:

```fhicl
physics.producers.NewSeeds: @local::JointRun1AOnline
```

The profiles expect the job to schedule the input producers. The Online profile
reads `SharedRawTC`. The proton profile reads `ProtonRawTC`, a time-cluster
collection the proton path must supply. The Offline profile reads `IndGroups`,
built from Offline tracker and calorimeter time clusters. Override `timeClusters`
when the job uses a different label. The fixed-grid example in
`TrkPatRec/fcl/jointHelixSeed.fcl` also configures `MergeTimeClusterHits`.

Both finder module names use `JointHelixProducer`. The mixed finder always
declares the straw-only time-cluster collection. The fixed finder declares it
when the second-track search is enabled. See `jointHelixParameters.fcl` for the
shared settings and the profile for overrides. In adaptive mode 2, the per-cluster
scan supplies the winding grid and pitch range when it succeeds.

The optional conversion track selection in `TrkReco/fcl/conversionTrackRepresentatives.fcl`
expects a job that scheduled the additional `FitUnmerged` and `FitJoint` fits.
