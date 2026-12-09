#ifndef TrkPatRec_JointHelixProducer_hh
#define TrkPatRec_JointHelixProducer_hh

// Both historical module names use this producer. The mixed finder also registers
// a time-cluster collection for tracks that relinquish a shared calorimeter hit.
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/Atom.h"
#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
// Enable runtime selection of the AVX2 preliminary straw score on supported CPUs.
#define EXACT_VECTOR_PROBE 1
#include "Offline/TrkPatRec/inc/JointHelixFit.hh"
#undef EXACT_VECTOR_PROBE

namespace mu2e {

  class JointHelixProducer : public art::EDProducer {

  public:
    struct Config {
      inline static const jointHelix::Config fitDefaults{};
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag>   rawHits                {Name("rawHits"),
          Comment("straw hit collection"), art::InputTag{"TrigMakeSH"}};
      fhicl::Atom<art::InputTag>   clusterHits            {Name("clusterHits"),
          Comment("combo hits indexed by the time clusters"), art::InputTag{"TrigFlagPH"}};
      fhicl::Atom<art::InputTag>   timeClusters           {Name("timeClusters"),
          Comment("input time clusters"), art::InputTag{"TrigTZClusterFinder"}};
      fhicl::Atom<bool> fitMixedPair{Name("fitMixedPair"), Comment("Compatibility with archived jobs that disabled the experimental simultaneous fit"), false};
      fhicl::Atom<bool> findMultipleHelices{Name("findMultipleHelices"),
          Comment("Search unused straw pulses for a second particle and suppress overlapping seeds"), false};
      fhicl::Atom<double> maxSharedHitFraction{Name("maxSharedHitFraction"),
          Comment("Maximum shared pulse fraction relative to the shorter seed for separate particles"), .5};
      fhicl::Atom<unsigned> adaptiveMode{Name("adaptiveMode"),
          Comment("0: fixed winding grid, 1: widen at an edge, 2: refine near two peaks, 3: extend that scan to low-momentum absorber electrons"), 0u};
      fhicl::Atom<bool>            skipImpossibleSupport  {Name("SkipImpossibleHitSupport"),
          Comment("skip clusters with insufficient hit support"), false};
      fhicl::Atom<bool>            protectedRequireCalo   {Name("ProtectedRequireCalo"),
          Comment("require a calo cluster for protected seeds"), false};
      fhicl::Atom<bool>            protectedEnabled       {Name("ProtectedEnabled"),
          Comment("enable the protected seed collection"), false};
      fhicl::Atom<bool>            protectedAudit         {Name("ProtectedAuditInBandAliases"),
          Comment("test winding aliases inside the protected search band"), true};
      fhicl::Atom<double>          protectedMaxEDep       {Name("ProtectedMaxEDepAvg"),
          Comment("maximum mean straw energy for protected seeds (MeV); negative disables"), -1.};
      fhicl::Atom<bool>            protectedViable        {Name("ProtectedViableOutputOnly"),
          Comment("count only viable protected seeds toward the limit"), false};
      fhicl::Atom<unsigned>        protectedMaxSeeds      {Name("ProtectedMaxSeedsPerCluster"),
          Comment("maximum protected seeds per time cluster"), 3};
      fhicl::Atom<unsigned>        bankMode               {Name("bankMode"),
          Comment("default output bank (0)"), 0};
      fhicl::Atom<bool>            auditInBandAliases     {Name("auditInBandAliases"),
          Comment("test aliases inside the default search band"), false};
      fhicl::Atom<bool>            viableOutputOnly       {Name("viableOutputOnly"),
          Comment("count only viable default seeds toward the limit"), false};
      fhicl::Atom<unsigned>        outputSupportHits      {Name("outputSupportHits"),
          Comment("minimum hits without a compatible calo cluster in the output quality test"), 11};
      fhicl::Atom<unsigned>        frequencies            {Name("frequencies"),
          Comment("trial winding rates per sign"), 32};
      fhicl::Atom<unsigned>        quadSubsets            {Name("quadSubsets"),
          Comment("four-hit subsets per winding rate"), 16};
      fhicl::Atom<unsigned>        caloPairSubsets        {Name("caloPairSubsets"),
          Comment("two-hit subsets with a calo cluster per winding rate"), 20};
      fhicl::Atom<unsigned>        maxHits                {Name("maxHits"),
          Comment("maximum hits sampled per time cluster"), 128};
      fhicl::Atom<unsigned>        maxSeedsPerCluster     {Name("maxSeedsPerCluster"),
          Comment("maximum default seeds per time cluster"), 3};
      fhicl::Atom<double>          caloSigma              {Name("caloSigma"),
          Comment("calo position uncertainty (mm)"), 30.};
      fhicl::Atom<bool>            enableAliasVeto        {Name("enableAliasVeto"),
          Comment("test competing winding rates"), true};
      fhicl::Sequence<double>      aliasFactors           {Name("aliasFactors"),
          Comment("winding rate multipliers for competing helices"), std::vector<double>{2.}};
      fhicl::Atom<double>          aliasMinMomentum       {Name("aliasMinMomentum"),
          Comment("minimum momentum for an alias competitor (MeV/c)"), 65.};
      fhicl::Atom<double>          aliasMinDeltaCost      {Name("aliasMinDeltaCost"),
          Comment("minimum cost difference for the alias veto"), 9.};
      fhicl::Atom<double>          aliasMinSharedFraction {Name("aliasMinSharedFraction"),
          Comment("minimum shared hit fraction for the alias veto"), .5};
      fhicl::Atom<float>           directionSignificance  {Name("directionSignificance"),
          Comment("minimum time slope significance for the direction estimate"), 3.f};

      // Winding search and seed acceptance
      fhicl::Atom<double>          qMin                   {Name("qMin"),
          Comment("Minimum trial absolute winding rate (rad/mm)"), fitDefaults.qMin};
      fhicl::Atom<double>          qMax                   {Name("qMax"),
          Comment("Maximum trial absolute winding rate (rad/mm)"), fitDefaults.qMax};
      fhicl::Atom<double>          minPt                  {Name("minPt"),
          Comment("Minimum transverse momentum (MeV/c), converted to radius in the event field"), fitDefaults.minPt};
      fhicl::Atom<double>          maxPt                  {Name("maxPt"),
          Comment("Maximum transverse momentum (MeV/c), converted to radius in the event field"), fitDefaults.maxPt};
      fhicl::Atom<double>          minMomentum            {Name("minMomentum"),
          Comment("Minimum fitted seed momentum (MeV/c)"), fitDefaults.minMomentum};
      fhicl::Atom<double>          maxMomentum            {Name("maxMomentum"),
          Comment("Maximum fitted seed momentum (MeV/c)"), fitDefaults.maxMomentum};
      fhicl::Atom<double>          minClusterSpan         {Name("minClusterSpan"),
          Comment("Minimum distance in z between the first and last straw hits (mm)"), fitDefaults.minClusterSpan};
      fhicl::Atom<std::size_t>     minInliers             {Name("minInliers"),
          Comment("Minimum distinct compatible straws on a fitted seed"), fitDefaults.minInliers};
      fhicl::Atom<double>          targetMinPitch         {Name("targetMinPitch"),
          Comment("Minimum absolute helix pitch in the target bank (mm/rad)"), jointHelix::defaultMinPitch};
      fhicl::Atom<double>          targetMaxPitch         {Name("targetMaxPitch"),
          Comment("Maximum absolute helix pitch in the target bank (mm/rad)"), jointHelix::defaultMaxPitch};
      fhicl::Atom<double>          targetD0Min            {Name("targetD0Min"),
          Comment("Minimum signed impact parameter in the target bank (mm)"), fitDefaults.targetD0Min};
      fhicl::Atom<double>          targetD0Max            {Name("targetD0Max"),
          Comment("Maximum signed impact parameter in the target bank (mm)"), fitDefaults.targetD0Max};
      fhicl::Atom<double>          targetMinPositiveMomentum{Name("targetMinPositiveMomentum"),
          Comment("Minimum target momentum for positive winding (MeV/c)"), fitDefaults.targetMinPositiveMomentum};
      fhicl::Atom<double>          targetMinNegativeMomentum{Name("targetMinNegativeMomentum"),
          Comment("Minimum target momentum for negative winding (MeV/c)"), fitDefaults.targetMinNegativeMomentum};

      // Ranking and refinement
      fhicl::Atom<std::size_t>     probeHits              {Name("probeHits"),
          Comment("Maximum distinct straws used for the preliminary score"), fitDefaults.probeHits};
      fhicl::Atom<std::size_t>     perFrequency           {Name("perFrequency"),
          Comment("Number of proposals kept per winding rate and shortlist"), fitDefaults.perFrequency};
      fhicl::Atom<std::size_t>     modeBank               {Name("modeBank"),
          Comment("Maximum distinct target modes kept during refinement"), fitDefaults.modeBank};
      fhicl::Atom<std::size_t>     challengerBank         {Name("challengerBank"),
          Comment("Maximum distinct competing modes kept during refinement"), fitDefaults.challengerBank};
      fhicl::Atom<std::size_t>     refineLevels           {Name("refineLevels"),
          Comment("Number of successive winding grid refinements"), fitDefaults.refineLevels};
      fhicl::Atom<std::size_t>     irlsIterations         {Name("irlsIterations"),
          Comment("Maximum joint fit iterations at each coarse refinement level"), fitDefaults.irlsIterations};
      fhicl::Atom<std::size_t>     nativeIterations       {Name("nativeIterations"),
          Comment("Maximum joint fit iterations using measured hit errors"), fitDefaults.nativeIterations};
      fhicl::Atom<std::size_t>     maxLineSearch          {Name("maxLineSearch"),
          Comment("Maximum step lengths tried per joint fit iteration"), fitDefaults.maxLineSearch};
      fhicl::Atom<double>          coarseCap              {Name("coarseCap"),
          Comment("Maximum per-straw cost for the coarse score"), fitDefaults.coarseCap};
      fhicl::Atom<double>          nativeCap              {Name("nativeCap"),
          Comment("Maximum per-straw cost using the measured hit covariance"), fitDefaults.nativeCap};
      fhicl::Atom<double>          inlierQ                {Name("inlierQ"),
          Comment("Maximum hit residual chi2 for inclusion in the fitted seed"), fitDefaults.inlierQ};
      fhicl::Atom<bool>            propagateZ             {Name("propagateZ"),
          Comment("Propagate hit z uncertainty into the transverse fit residual"), fitDefaults.propagateZ};
      fhicl::Atom<std::uint64_t>   randomSeed             {Name("randomSeed"),
          Comment("Starting state for the reproducible hit-subset sampler"), fitDefaults.randomSeed};
      fhicl::Atom<double>          looseMinRadiusScale    {Name("looseMinRadiusScale"),
          Comment("Fraction of the minimum radius used to screen initial proposals"), fitDefaults.looseMinRadiusScale};
      fhicl::Atom<double>          looseMaxRadiusScale    {Name("looseMaxRadiusScale"),
          Comment("Multiple of the maximum radius allowed in initial proposals"), fitDefaults.looseMaxRadiusScale};
      fhicl::Atom<double>          looseCenterScale       {Name("looseCenterScale"),
          Comment("Maximum center distance in units of the upper radius bound"), fitDefaults.looseCenterScale};
      fhicl::Atom<double>          mergeDistance          {Name("mergeDistance"),
          Comment("Minimum transverse RMS distance tolerance for equivalent modes (mm)"), fitDefaults.mergeDistance};
      fhicl::Atom<double>          mergePhase             {Name("mergePhase"),
          Comment("Maximum accumulated phase difference for equivalent modes (rad)"), fitDefaults.mergePhase};
      fhicl::Atom<double>          refineStepDivisor      {Name("refineStepDivisor"),
          Comment("Factor by which the winding grid step shrinks per level"), fitDefaults.refineStepDivisor};
      fhicl::Atom<double>          coarseSigmaDivisor     {Name("coarseSigmaDivisor"),
          Comment("Divide radius times phase uncertainty by this to obtain the coarse position error"), fitDefaults.coarseSigmaDivisor};
      fhicl::Atom<double>          trustStepFraction      {Name("trustStepFraction"),
          Comment("Maximum winding correction as a fraction of the grid step"), fitDefaults.trustStepFraction};

      // Alternate-winding fit
      fhicl::Atom<double>          aliasQMin              {Name("aliasQMin"),
          Comment("Minimum absolute winding rate for an alternate hypothesis (rad/mm)"), fitDefaults.aliasQMin};
      fhicl::Atom<double>          aliasQMax              {Name("aliasQMax"),
          Comment("Maximum absolute winding rate for an alternate hypothesis (rad/mm)"), fitDefaults.aliasQMax};
      fhicl::Atom<double>          aliasSigma             {Name("aliasSigma"),
          Comment("Extra transverse uncertainty during the first alternate fit (mm)"), fitDefaults.aliasSigma};
      fhicl::Atom<double>          aliasOffsetFraction    {Name("aliasOffsetFraction"),
          Comment("Fractional offsets tried on either side of the alternate winding rate"), fitDefaults.aliasOffsetFraction};
      fhicl::Atom<double>          aliasCoarseStep        {Name("aliasCoarseStep"),
          Comment("Coarse winding step limit as a fraction of the alternate winding rate"), fitDefaults.aliasCoarseStep};
      fhicl::Atom<double>          aliasNativeStep        {Name("aliasNativeStep"),
          Comment("Final winding step limit as a fraction of the alternate winding rate"), fitDefaults.aliasNativeStep};
      fhicl::Atom<unsigned>        aliasCoarseIterations  {Name("aliasCoarseIterations"),
          Comment("Maximum coarse fit iterations for an alternate winding"), fitDefaults.aliasCoarseIterations};
      fhicl::Atom<unsigned>        aliasNativeIterations  {Name("aliasNativeIterations"),
          Comment("Maximum final fit iterations for an alternate winding"), fitDefaults.aliasNativeIterations};

      // Seed chi2 reported to the helix merger
      fhicl::Atom<double>          circleWeightScale      {Name("circleWeightScale"),
          Comment("Inverse variance multiplier in the reported circle chi2"), 1.1};
      fhicl::Atom<double>          phiZWeightScale        {Name("phiZWeightScale"),
          Comment("Inverse variance multiplier in the reported phi-z chi2"), .75};

      // Optional output quality check (viableOutputOnly and ProtectedViableOutputOnly)
      fhicl::Atom<float>           outputMaxEDep          {Name("outputMaxEDep"),
          Comment("Maximum mean straw energy deposit (MeV)"), .0025f};
      fhicl::Atom<unsigned>        outputMinCoreHits      {Name("outputMinCoreHits"),
          Comment("Minimum retained straws within the core residual cut"), 8};
      fhicl::Atom<double>          outputCoreMaxChi2      {Name("outputCoreMaxChi2"),
          Comment("Maximum chi2 per core straw including boundary tolerance"), 9.001};
      fhicl::Atom<double>          outputMaxReducedChi2   {Name("outputMaxReducedChi2"),
          Comment("Maximum chi2 per degree of freedom over all retained straws"), 8};
      fhicl::Atom<double>          outputCaloSigma        {Name("outputCaloSigma"),
          Comment("Transverse position uncertainty for the output calo match (mm)"), 30};
      fhicl::Atom<double>          outputCaloMaxChi2      {Name("outputCaloMaxChi2"),
          Comment("Maximum squared transverse calo residual divided by its variance"), 9};
    };

    using Parameters = art::EDProducer::Table<Config>;

    JointHelixProducer(Parameters const& p, bool saveStrawClusters);

  private:
    // seed selection and input collections
    bool findMultipleHelices_, saveStrawClusters_;
    std::array<size_t,2> caloStats_{};
    double maxSharedHitFraction_;
    unsigned adaptiveMode_;
    bool skipImpossibleSupport_, protectedRequireCalo_;
    bool protectedEnabled_, protectedAudit_, protectedViable_;
    unsigned protectedMaxSeeds_;
    double protectedMaxEDep_;
    bool viableOutputOnly_;
    unsigned outputSupportHits_;
    double targetMinPitch_;
    double targetMaxPitch_;
    double circleWeightScale_;
    double phiZWeightScale_;
    float outputMaxEDep_;
    unsigned outputMinCoreHits_;
    double outputCoreMaxChi2_;
    double outputMaxReducedChi2_;
    double outputCaloSigma_;
    double outputCaloMaxChi2_;
    art::InputTag rawTag_, phTag_, tcTag_;
    jointHelix::Config cfg_;
    unsigned maxSeeds_;
    double caloSigma_;
    float directionSignificance_;

    std::optional<HelixSeed> makeSeed(jointHelix::Model const& model,
                                      std::vector<jointHelix::Hit> const& hits,
                                      art::ValidHandle<ComboHitCollection> const& strawHits,
                                      art::Ptr<TimeCluster> const& cluster,
                                      Tracker const& tracker) const;
    bool passesNecessaryOutputQuality(HelixSeed const& seed, Calorimeter const& calo,
                                      double offset) const;

    void produce(art::Event& artEvent) override;
    void endJob() override;
  };
}

#endif
