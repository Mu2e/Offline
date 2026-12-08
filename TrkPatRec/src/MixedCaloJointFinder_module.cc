///////////////////////////////////////////////////////////////////////////////
// MixedCaloJointFinder
// Fit the transverse circle and winding rate to straw hits in a time cluster.
// The seed search is in JointHelixFit.hh. For the stock APR seed, see
// AgnosticHelixFinder::saveHelix and the corresponding steps in makeSeed below.
///////////////////////////////////////////////////////////////////////////////

#define EXACT_VECTOR_PROBE 1

#include "Offline/TrkPatRec/inc/HelixSeedConsistency.hh"
#include "Offline/TrkPatRec/inc/JointHelixFit.hh"
#include <complex>
#include <numeric>
#include "Offline/TrkPatRec/inc/MixedHelixFit.hh"
#include "Offline/TrkPatRec/inc/NativeHelixSeedAdapter.hh"
#include "Offline/TrkPatRec/inc/StrawHelixQuality.hh"

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"

#include "Offline/BFieldGeom/inc/BFieldManager.hh"
#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/GeometryService/inc/DetectorSystem.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"

#include "Offline/RecoDataProducts/inc/CaloCluster.hh"

#include "Offline/Mu2eUtilities/inc/LsqSums4.hh"

#include <map>
#include <memory>
#include <optional>
#include <set>

namespace mu2e {

  class MixedCaloJointFinder : public art::EDProducer {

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
      fhicl::Atom<bool> fitMixedPair{Name("fitMixedPair"), Comment("Fit two simultaneous straw trajectories in a mixed time cluster"), false};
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

  private:
    // seed selection and input collections
    bool fitMixedPair_, findMultipleHelices_;
    std::array<size_t,5> mixedStats_{};
    std::array<size_t,2> caloStats_{};
    void endJob() override {
      if (findMultipleHelices_) std::clog << "JointCalo assigned detached " << caloStats_[0] << " " << caloStats_[1] << "\n";
      if (fitMixedPair_) std::clog << "MixedCaloJointFinder eligible ranked refitSteps supported written";
      if (fitMixedPair_) { for (auto v : mixedStats_) std::clog << " " << v; std::clog << "\n"; }
    }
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

  public:
    using Parameters = art::EDProducer::Table<Config>;

    explicit MixedCaloJointFinder(Parameters const& p);
    void produce(art::Event& artEvent) override;
  };

  //-----------------------------------------------------------------------------
  // constructor
  //-----------------------------------------------------------------------------
  MixedCaloJointFinder::MixedCaloJointFinder(Parameters const& p) :
      EDProducer{p}, rawTag_(p().rawHits()), phTag_(p().clusterHits()), tcTag_(p().timeClusters()),
      maxSeeds_(p().maxSeedsPerCluster()), caloSigma_(p().caloSigma()),
      directionSignificance_(p().directionSignificance()) {
    if (p().bankMode() != 0)
      throw cet::exception("RECO") << "Dual-bank default output must retain legacy bankMode0";
    fitMixedPair_ = p().fitMixedPair();
    findMultipleHelices_ = p().findMultipleHelices();
    maxSharedHitFraction_ = p().maxSharedHitFraction();
    if (!(maxSharedHitFraction_ >= 0. && maxSharedHitFraction_ < 1.))
      throw cet::exception("RECO") << "maxSharedHitFraction must be in [0, 1)";
    adaptiveMode_ = p().adaptiveMode();
    skipImpossibleSupport_ = p().skipImpossibleSupport();
    protectedRequireCalo_ = p().protectedRequireCalo();
    protectedMaxEDep_ = p().protectedMaxEDep();
    if (!std::isfinite(protectedMaxEDep_))
      throw cet::exception("RECO") << "ProtectedMaxEDepAvg must be finite (negative disables)";
    cfg_.singletonProbeFast = true;
    cfg_.targetKinematicBank = false;
    protectedEnabled_ = p().protectedEnabled();
    protectedAudit_ = p().protectedAudit();
    protectedViable_ = p().protectedViable();
    protectedMaxSeeds_ = p().protectedMaxSeeds();
    cfg_.auditInBandAliases = p().auditInBandAliases();
    viableOutputOnly_ = p().viableOutputOnly();
    outputSupportHits_ = p().outputSupportHits();
    cfg_.frequenciesPerSign = p().frequencies();
    cfg_.quadSubsets = p().quadSubsets();
    cfg_.caloPairSubsets = p().caloPairSubsets();
    cfg_.maxHits = p().maxHits();
    cfg_.aliasCheck = p().enableAliasVeto();
    cfg_.aliasFactors = p().aliasFactors();
    cfg_.aliasMinMomentum = p().aliasMinMomentum();
    cfg_.aliasMinDeltaCost = p().aliasMinDeltaCost();
    cfg_.aliasMinSharedFraction = p().aliasMinSharedFraction();

    cfg_.qMin = p().qMin();
    cfg_.qMax = p().qMax();
    cfg_.minPt = p().minPt();
    cfg_.maxPt = p().maxPt();
    cfg_.minMomentum = p().minMomentum();
    cfg_.maxMomentum = p().maxMomentum();
    cfg_.minClusterSpan = p().minClusterSpan();
    cfg_.minInliers = p().minInliers();
    targetMinPitch_ = p().targetMinPitch();
    targetMaxPitch_ = p().targetMaxPitch();
    cfg_.targetD0Min = p().targetD0Min();
    cfg_.targetD0Max = p().targetD0Max();
    cfg_.targetMinPositiveMomentum = p().targetMinPositiveMomentum();
    cfg_.targetMinNegativeMomentum = p().targetMinNegativeMomentum();
    cfg_.probeHits = p().probeHits();
    cfg_.perFrequency = p().perFrequency();
    cfg_.modeBank = p().modeBank();
    cfg_.challengerBank = p().challengerBank();
    cfg_.refineLevels = p().refineLevels();
    cfg_.irlsIterations = p().irlsIterations();
    cfg_.nativeIterations = p().nativeIterations();
    cfg_.maxLineSearch = p().maxLineSearch();
    cfg_.coarseCap = p().coarseCap();
    cfg_.nativeCap = p().nativeCap();
    cfg_.inlierQ = p().inlierQ();
    cfg_.propagateZ = p().propagateZ();
    cfg_.randomSeed = p().randomSeed();
    cfg_.looseMinRadiusScale = p().looseMinRadiusScale();
    cfg_.looseMaxRadiusScale = p().looseMaxRadiusScale();
    cfg_.looseCenterScale = p().looseCenterScale();
    cfg_.mergeDistance = p().mergeDistance();
    cfg_.mergePhase = p().mergePhase();
    cfg_.refineStepDivisor = p().refineStepDivisor();
    cfg_.coarseSigmaDivisor = p().coarseSigmaDivisor();
    cfg_.trustStepFraction = p().trustStepFraction();
    cfg_.aliasQMin = p().aliasQMin();
    cfg_.aliasQMax = p().aliasQMax();
    cfg_.aliasSigma = p().aliasSigma();
    cfg_.aliasOffsetFraction = p().aliasOffsetFraction();
    cfg_.aliasCoarseStep = p().aliasCoarseStep();
    cfg_.aliasNativeStep = p().aliasNativeStep();
    cfg_.aliasCoarseIterations = p().aliasCoarseIterations();
    cfg_.aliasNativeIterations = p().aliasNativeIterations();
    circleWeightScale_ = p().circleWeightScale();
    phiZWeightScale_ = p().phiZWeightScale();
    outputMaxEDep_ = p().outputMaxEDep();
    outputMinCoreHits_ = p().outputMinCoreHits();
    outputCoreMaxChi2_ = p().outputCoreMaxChi2();
    outputMaxReducedChi2_ = p().outputMaxReducedChi2();
    outputCaloSigma_ = p().outputCaloSigma();
    outputCaloMaxChi2_ = p().outputCaloMaxChi2();
    // Validate configurable scales once, before they reach a denominator or a fit.
    for (double value : {cfg_.minPt,
                         cfg_.maxPt,
                         cfg_.qMin,
                         cfg_.qMax,
                         cfg_.aliasQMin,
                         cfg_.aliasQMax,
                         targetMinPitch_,
                         targetMaxPitch_,
                         cfg_.coarseSigmaDivisor,
                         cfg_.trustStepFraction,
                         cfg_.looseMinRadiusScale,
                         cfg_.looseMaxRadiusScale,
                         cfg_.looseCenterScale,
                         cfg_.aliasSigma,
                         cfg_.aliasCoarseStep,
                         cfg_.aliasNativeStep,
                         cfg_.mergeDistance,
                         cfg_.mergePhase,
                         cfg_.coarseCap,
                         cfg_.nativeCap,
                         cfg_.inlierQ,
                         caloSigma_,
                         circleWeightScale_,
                         phiZWeightScale_,
                         outputCaloSigma_,
                         cfg_.minClusterSpan})
      if (!std::isfinite(value) || value <= 0)
        throw cet::exception("RECO") << "MixedCaloJointFinder requires finite positive search scales";
    if (!(std::isfinite(cfg_.refineStepDivisor) && cfg_.refineStepDivisor > 1 &&
          cfg_.minPt <= cfg_.maxPt && cfg_.qMin < cfg_.qMax && cfg_.aliasQMin < cfg_.aliasQMax &&
          cfg_.aliasOffsetFraction >= 0 && cfg_.aliasOffsetFraction < 1 && cfg_.randomSeed != 0))
      throw cet::exception("RECO") << "Invalid winding search, refinement, or sampling settings";
    for (double value : {cfg_.minMomentum, cfg_.maxMomentum, cfg_.targetMinPositiveMomentum,
                         cfg_.targetMinNegativeMomentum, static_cast<double>(outputMaxEDep_),
                         outputCoreMaxChi2_, outputMaxReducedChi2_, outputCaloMaxChi2_})
      if (!std::isfinite(value) || value < 0)
        throw cet::exception("RECO") << "MixedCaloJointFinder requires finite nonnegative cuts";
    if (!(cfg_.minMomentum <= cfg_.maxMomentum && std::isfinite(cfg_.targetD0Min) &&
          std::isfinite(cfg_.targetD0Max) && cfg_.targetD0Min <= cfg_.targetD0Max))
      throw cet::exception("RECO") << "Invalid momentum or impact-parameter range";
    if (targetMaxPitch_ < targetMinPitch_)
      throw cet::exception("RECO") << "Invalid target pitch bounds (mm/rad)";
    cfg_.eligibleQMin = 1. / targetMaxPitch_;
    cfg_.eligibleQMax = 1. / targetMinPitch_;

    // test all modes for aliases before selecting output seeds
    cfg_.aliasCheckModes = cfg_.modeBank;
    if (cfg_.aliasFactors.empty() || !std::isfinite(cfg_.aliasMinMomentum) ||
        cfg_.aliasMinMomentum < 0 || !std::isfinite(cfg_.aliasMinDeltaCost) ||
        cfg_.aliasMinDeltaCost < 0 || !std::isfinite(cfg_.aliasMinSharedFraction) ||
        cfg_.aliasMinSharedFraction < 0 || cfg_.aliasMinSharedFraction > 1)
      throw cet::exception("RECO") << "Invalid alias configuration";
    for (double factor : cfg_.aliasFactors)
      if (!std::isfinite(factor) || factor == 0)
        throw cet::exception("RECO") << "Invalid alias frequency factor";
    produces<HelixSeedCollection>("protected");
    produces<HelixSeedCollection>("protectedAliasRejected");
    produces<HelixSeedCollection>("protectedOutputRejected");
    produces<HelixSeedCollection>("protectedEnergyRejected");
    produces<HelixSeedCollection>("aliasRejected");
    produces<HelixSeedCollection>("outputRejected");
    consumes<ComboHitCollection>(rawTag_);
    consumes<ComboHitCollection>(phTag_);
    consumes<TimeClusterCollection>(tcTag_);
    produces<TimeClusterCollection>("mixedStrawClusters");
    produces<HelixSeedCollection>();
  }

  //-----------------------------------------------------------------------------
  // event entry point
  //-----------------------------------------------------------------------------
  // The initial broad scan fits x+iy = center + amplitude * exp(i*q*z).
  // Removing the two means eliminates the center. Both rotation signs are tested.
  template<unsigned sites>
  static void scanWindings(jointHelix::Config& cfg, unsigned mode,
                             std::vector<jointHelix::Hit> const& hits) {
    static_assert(sites <= 32, "one winding per trial-mask bit");
    constexpr double low = .0005, step = .00125;
    using Complex = std::complex<double>;
    std::array<Complex,sites> phase{}, left{}, right{};
    Complex mean{};
    double meanZ = 0, minZ=hits.front().z,maxZ=minZ;
    for (auto const& h : hits) {
      mean += Complex(h.x,h.y); meanZ += h.z;
      minZ=std::min(minZ,h.z); maxZ=std::max(maxZ,h.z);
    }
    if (maxZ-minZ < 1.) return;
    const double n=hits.size();
    mean/=n; meanZ/=n;
    for (auto const& h : hits) {
      const double z=h.z-meanZ;
      Complex u=std::polar(1.,low*z), advance=std::polar(1.,step*z);
      const Complex w=Complex(h.x,h.y)-mean;
      for (unsigned i=0;i<sites;++i,u*=advance) {
        phase[i]+=u; left[i]+=std::conj(u)*w; right[i]+=u*w;
      }
    }
    std::array<double,sites> score{};
    for (unsigned i=0;i<sites;++i)
      score[i]=std::max(std::norm(left[i]),std::norm(right[i]))/
        std::max(1.e-12,n-std::norm(phase[i])/n);
    const unsigned best=std::max_element(score.begin(),score.end())-score.begin();
    if (mode==1) {
      if (best<2) {cfg.qMin=low;cfg.eligibleQMin=1./2100.;cfg.frequenciesPerSign=7;}
      if (best>6) {cfg.qMax=low+10*step;cfg.eligibleQMax=1./75.;cfg.frequenciesPerSign=9;}
      return;
    }
    cfg.qMin = low;
    cfg.qMax = low + (sites - 1) * step;
    cfg.frequenciesPerSign = sites;
    cfg.eligibleQMin = 1. / 2100.;
    cfg.eligibleQMax = std::max(1. / 75., cfg.qMax);
    unsigned second=sites;
    for (unsigned i=0;i<sites;++i) {
      if (std::abs(static_cast<int>(i)-static_cast<int>(best))<3) continue;
      if ((i && score[i]<score[i-1]) || (i+1<sites && score[i]<score[i+1])) continue;
      if (second==sites || score[i]>score[second]) second=i;
    }
    // If there is only one peak, also retain the primary conversion band center.
    if (second==sites) second=4;
    cfg.trialMask=0;
    for (unsigned i=0;i<sites;++i)
      if (std::abs(int(i)-int(best))<=1 || std::abs(int(i)-int(second))<=1)
        cfg.trialMask |= 1u << i;
  }

  static void chooseWindings(jointHelix::Config& cfg, unsigned mode,
                             std::vector<jointHelix::Hit> const& hits) {
    if (!mode || hits.size() < 4) return;
    // A small longitudinal momentum means a large azimuthal turn per mm of z.
    // Extend the grid from 13 to 25.5 rad/m for the absorber calibration path.
    // The spacing and the number of peaks passed to the fit stay the same.
    if (mode == 3)
      scanWindings<21>(cfg, mode, hits);
    else
      scanWindings<11>(cfg, mode, hits);
  }

  // The adapter gives every seed a direct parent in the raw straw-hit collection.
  // These are pulse indices, so two particles may still cross the same wire.
  static std::set<unsigned> strawPulses(HelixSeed const& seed) {
    ComboHitCollection::SHIV indices;
    seed.hits().fillStrawHitIndices(indices, StrawIdMask::uniquestraw);
    return {indices.begin(), indices.end()};
  }

  static bool betterSupported(HelixSeed const& a, HelixSeed const& b) {
    if (a.hits().size() != b.hits().size())
      return a.hits().size() > b.hits().size();
    return a.helix().chi2dZPhi() + a.helix().chi2dXY()
         < b.helix().chi2dZPhi() + b.helix().chi2dXY();
  }

  // Overlapping time clusters and winding aliases can both report the same track.
  // Compare raw measurements across the event, retaining the better supported seed.
  static void suppressSharedSeeds(HelixSeedCollection& seeds, double maxSharedFraction) {
    if (seeds.size() < 2) return;
    std::vector<size_t> order(seeds.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      return betterSupported(seeds[a], seeds[b]);
    });
    std::vector<std::set<unsigned>> acceptedHits;
    std::vector<bool> keep(seeds.size(), false);
    for (size_t i : order) {
      auto hits = strawPulses(seeds[i]);
      bool shared = std::any_of(acceptedHits.begin(), acceptedHits.end(), [&](auto const& other) {
        size_t both = 0;
        for (auto hit : hits)
          both += other.count(hit);
        return both > maxSharedFraction * std::min(hits.size(), other.size());
      });
      if (!shared) {
        keep[i] = true;
        acceptedHits.push_back(std::move(hits));
      }
    }
    HelixSeedCollection distinct;
    for (size_t i = 0; i < seeds.size(); ++i)
      if (keep[i]) distinct.push_back(std::move(seeds[i]));
    seeds.swap(distinct);
  }

  void MixedCaloJointFinder::produce(art::Event& artEvent) {
    auto strawHits = artEvent.getValidHandle<ComboHitCollection>(rawTag_);
    auto clusterHits = artEvent.getValidHandle<ComboHitCollection>(phTag_);
    auto timeClusters = artEvent.getValidHandle<TimeClusterCollection>(tcTag_);

    std::set<art::Ptr<CaloCluster>> contested;
    auto output = std::make_unique<HelixSeedCollection>();
    auto rejected = std::make_unique<HelixSeedCollection>();
    auto outputRejected = std::make_unique<HelixSeedCollection>();
    auto protectedOutput = std::make_unique<HelixSeedCollection>();
    auto protectedRejected = std::make_unique<HelixSeedCollection>();
    auto protectedOutputRejected = std::make_unique<HelixSeedCollection>();
    auto protectedEnergyRejected = std::make_unique<HelixSeedCollection>();

    GeomHandle<Tracker> tracker;
    GeomHandle<DetectorSystem> ds;
    GeomHandle<BFieldManager> bf;
    GeomHandle<Calorimeter> calo;
    auto cfg = cfg_;
    cfg.bfieldConversion = jointHelix::momentumPerMmTesla *
                           std::abs(bf->getBField(ds->toMu2e(CLHEP::Hep3Vector(0, 0, 0))).z());
    cfg.minRadius = cfg.minPt / cfg.bfieldConversion;
    cfg.maxRadius = cfg.maxPt / cfg.bfieldConversion;
    const double caloOffset = .5 * (calo->G4Info().get<double>("diskCaseZLength") +
                                    calo->G4Info().get<double>("BPPipeZOffset") +
                                    calo->G4Info().get<double>("BPHoleZLength") +
                                    calo->G4Info().get<double>("FEEZLength"));

    for (size_t clusterIndex = 0; clusterIndex < timeClusters->size(); ++clusterIndex) {
      auto const& timeCluster = timeClusters->at(clusterIndex);
      std::set<unsigned> strawHitIndices;

      // collect the distinct straw hits in this time cluster
      for (auto clusterHitIndex : timeCluster.hits()) {
        ComboHitCollection::SHIV sh;
        auto parent =
            clusterHits->fillStrawHitIndices(clusterHitIndex, sh, StrawIdMask::uniquestraw);
        if (parent != strawHits.product())
          throw cet::exception("RECO") << "TC raw parent identity mismatch";
        strawHitIndices.insert(sh.begin(), sh.end());
      }

      // express each straw measurement and its covariance in tracker coordinates
      std::vector<jointHelix::Hit> hits;
      hits.reserve(strawHitIndices.size());
      for (auto i : strawHitIndices) {
        auto const& h = strawHits->at(i);
        auto const& p = h.pos();
        auto u = h.uDir(), v = h.vDir(), w = h.wDir();
        auto cv = [&](double ua, double ub, double va, double vb, double wa, double wb) {
          return h.uVar() * ua * ub + h.vVar() * va * vb + h.wVar() * wa * wb;
        };
        jointHelix::Hit b;
        b.id = i;
        b.strawId = h.strawId().asUint16();
        b.x = p.x();
        b.y = p.y();
        b.z = p.z();
        b.cxx = cv(u.x(), u.x(), v.x(), v.x(), w.x(), w.x());
        b.cxy = cv(u.x(), u.y(), v.x(), v.y(), w.x(), w.y());
        b.cyy = cv(u.y(), u.y(), v.y(), v.y(), w.y(), w.y());
        b.cxz = cv(u.x(), u.z(), v.x(), v.z(), w.x(), w.z());
        b.cyz = cv(u.y(), u.z(), v.y(), v.z(), w.y(), w.z());
        b.zVar = cv(u.z(), u.z(), v.z(), v.z(), w.z(), w.z());
        hits.push_back(b);
      }

      // transform the calo cluster position to tracker coordinates
      std::optional<jointHelix::Hit> anchor;
      auto caloClusterPtr = timeCluster.caloCluster();
      if (caloClusterPtr.isNonnull() && caloClusterPtr.isAvailable()) {
        auto p = calo->mu2eToTracker(
            calo->diskToMu2e(caloClusterPtr->diskID(), caloClusterPtr->cog3Vector()));
        jointHelix::Hit c;
        c.x = p.x();
        c.y = p.y();
        c.z = p.z() - caloOffset;
        c.cxx = c.cyy = caloSigma_ * caloSigma_;
        anchor = c;
      }

      // find helices for both winding signs
      auto clusterConfig=cfg;
      chooseWindings(clusterConfig, adaptiveMode_, hits);
      auto result = jointHelix::CaloGuardSeeder(clusterConfig, protectedEnabled_, protectedAudit_,
                                                skipImpossibleSupport_, protectedRequireCalo_)
                        .seed(hits, anchor);
      art::Ptr<TimeCluster> clusterPtr(timeClusters, clusterIndex);
      auto emitBank = [&](jointHelix::Result const& bankResult, HelixSeedCollection& accepted,
                          HelixSeedCollection& aliasRejected, HelixSeedCollection& qualityRejected,
                          unsigned limit, bool viableOnly, HelixSeedCollection* energyRejected) {
        jointHelix::OutputSlotPolicy slots(limit, viableOnly);
        for (auto const& m : bankResult.modes) {
          if (slots.full())
            break;
          auto seed = makeSeed(m, hits, strawHits, clusterPtr, *tracker);
          if (!seed)
            continue;

          // The default policy also counts rejected seeds toward the per-cluster limit.
          // In viable-only mode the next candidate can fill that slot.
          bool necessary = true;
          if (viableOnly && !m.aliasDominated)
            necessary = passesNecessaryOutputQuality(*seed, *calo, caloOffset);
          auto route = slots.record(m.aliasDominated, necessary);
          // A protected seed that fails the energy cut still uses its assigned slot.
          if (route == jointHelix::SeedRoute::accepted && energyRejected &&
              protectedMaxEDep_ >= 0) {
            const double mean = seed->hits().eDepAvg();
            if (seed->hits().empty() || !std::isfinite(mean) || mean > protectedMaxEDep_) {
              energyRejected->push_back(std::move(*seed));
              continue;
            }
          }
          if (route == jointHelix::SeedRoute::aliasRejected) {
            aliasRejected.push_back(std::move(*seed));
          } else if (route == jointHelix::SeedRoute::outputRejected) {
            qualityRejected.push_back(std::move(*seed));
          } else {
            accepted.push_back(std::move(*seed));
          }
        }
      };
      std::vector<jointHelix::Model> mixedStarts;
      auto addMixedStarts = [&](jointHelix::Result const& proposals) {
        if (!fitMixedPair_ || hits.size() > cfg.maxHits || hits.size() < 2*cfg.minInliers) return;
        for (auto const& m : proposals.modes)
          if (!m.aliasDominated) mixedStarts.push_back(m);
      };
      addMixedStarts(result.legacy);
      const auto firstInCluster = output->size();
      emitBank(result.legacy, *output, *rejected, *outputRejected, maxSeeds_, viableOutputOnly_,
               nullptr);
      if (protectedEnabled_)
        emitBank(result.protectedBank, *protectedOutput, *protectedRejected,
                 *protectedOutputRejected, protectedMaxSeeds_, protectedViable_,
                 protectedEnergyRejected.get());
      if (findMultipleHelices_ && output->size() > firstInCluster) {
        // Use the first fit with the strongest measured support, then rediscover
        // the winding on the remaining hits. A second winding of the first helix
        // does not supply independent evidence for a second particle.
        auto first = output->begin() + firstInCluster;
        auto best = std::min_element(first, output->end(), betterSupported);
        auto claimed = strawPulses(*best);
        std::vector<jointHelix::Hit> remaining;
        for (auto const& h : hits)
          if (!claimed.count(h.id)) remaining.push_back(h);
        if (remaining.size() >= cfg.minInliers) {
          auto nextConfig = cfg;
          chooseWindings(nextConfig, adaptiveMode_, remaining);
          auto second = jointHelix::CaloGuardSeeder(nextConfig, false, false,
                                                    skipImpossibleSupport_, false)
                            .seed(remaining, std::nullopt);
          addMixedStarts(second.legacy);
          std::optional<HelixSeed> bestSecond;
          for (auto const& m : second.legacy.modes) {
            if (m.aliasDominated) continue;
            auto seed = makeSeed(m, remaining, strawHits, clusterPtr, *tracker);
            if (!seed) continue;
            if (!bestSecond || betterSupported(*seed, *bestSecond))
              bestSecond = std::move(seed);
          }
          if (bestSecond) {
            if(anchor) contested.insert(caloClusterPtr);
            output->push_back(std::move(*bestSecond));
          }
        }
      }
      if (fitMixedPair_ && findMultipleHelices_ && hits.size() >= 2*cfg.minInliers && hits.size() <= cfg.maxHits) {
        if(auto paired=jointHelix::fitMixed(hits,mixedStarts,clusterConfig,mixedStats_)) {
          // The two histories now own disjoint measured straws. Build both native
          // HelixSeeds from these assignments and retain the ordinary candidates.
          std::array<std::optional<HelixSeed>,2> candidates;
          for (size_t j=0;j<2;++j) {
            candidates[j]=makeSeed(paired->models[j],paired->support.owners[j],strawHits,clusterPtr,*tracker);
          }
          if(candidates[0] && candidates[1]) {
            ++mixedStats_[4];
            if (anchor) contested.insert(caloClusterPtr);
            output->push_back(std::move(*candidates[0]));
            output->push_back(std::move(*candidates[1]));
          }
        }
      }
    }

    if (findMultipleHelices_) suppressSharedSeeds(*output, maxSharedHitFraction_);
    // A time group can contain two tracks and one measured calorimeter cluster.
    // Give that measurement to its closest compatible output helix. A different
    // particle still keeps its measured straw time, hits, and a persistent time
    // cluster. Decide after overlap removal so rejected aliases cannot win it.
    auto ownClusters = std::make_unique<TimeClusterCollection>();
    auto pid = artEvent.getProductID<TimeClusterCollection>("mixedStrawClusters");
    auto getter = artEvent.productGetter(pid);
    std::map<art::Ptr<CaloCluster>,std::vector<size_t>> competitors;
    for (size_t i=0;i<output->size();++i) {
      auto const& cc=output->at(i).caloCluster();
      if (contested.count(cc)) competitors[cc].push_back(i);
    }
    for (auto const& [cc,indices] : competitors) {
      auto point=calo->mu2eToTracker(calo->diskToMu2e(cc->diskID(),cc->cog3Vector()));
      auto owner=output->size();
      double lowest=std::numeric_limits<double>::infinity();
      for (auto i : indices) {
        auto const& hel=output->at(i).helix();
        double q=research::calorimeterSpatialQ(hel.centerx(),hel.centery(),hel.radius(),hel.lambda(),
                       hel.fz0(),point.x(),point.y(),point.z()-caloOffset,outputCaloSigma_);
        if (q<=outputCaloMaxChi2_ && q<lowest) { lowest=q;owner=i; }
      }
      for (auto i : indices) {
        auto& seed=output->at(i);
        if (i==owner) { ++caloStats_[0];continue; }
        TimeCluster strawOnly;
        auto ids=strawPulses(seed);
        strawOnly._strawHitIdxs.assign(ids.begin(),ids.end());
        strawOnly._nsh=ids.size();
        strawOnly._t0=seed.t0();
        for (auto raw : ids) strawOnly._pos+=strawHits->at(raw).pos();
        strawOnly._pos/=static_cast<float>(ids.size());
        seed._timeCluster=art::Ptr<TimeCluster>(pid,ownClusters->size(),getter);
        ownClusters->push_back(std::move(strawOnly));
        ++caloStats_[1];
      }
    }
    artEvent.put(std::move(ownClusters),"mixedStrawClusters");
    artEvent.put(std::move(output));
    artEvent.put(std::move(rejected), "aliasRejected");
    artEvent.put(std::move(outputRejected), "outputRejected");
    artEvent.put(std::move(protectedOutput), "protected");
    artEvent.put(std::move(protectedRejected), "protectedAliasRejected");
    artEvent.put(std::move(protectedOutputRejected), "protectedOutputRejected");
    artEvent.put(std::move(protectedEnergyRejected), "protectedEnergyRejected");
  }

  //-----------------------------------------------------------------------------
  // construct the HelixSeed for one fitted winding hypothesis
  //-----------------------------------------------------------------------------
  std::optional<HelixSeed>
  MixedCaloJointFinder::makeSeed(jointHelix::Model const& model,
                             std::vector<jointHelix::Hit> const& hits,
                             art::ValidHandle<ComboHitCollection> const& strawHits,
                             art::Ptr<TimeCluster> const& cluster, Tracker const& tracker) const {
    // Revisit the full cluster, including pulses omitted from the fit sample.
    // During winding comparison the best pulse is tested against the residual cut.
    // Here the cut comes first: keep the lowest-cost passing pulse per straw.
    std::map<uint64_t, std::pair<double, size_t>> best;
    for (auto const& h : hits) {
      auto base = jointHelix::detail::basis(h, model.q, model.z0, 0);
      auto b = cfg_.propagateZ ? jointHelix::detail::projectedBasis(h, base, base, model, 0, false)
                               : base;
      double chi = jointHelix::detail::residual(h, b, model);
      if (chi < cfg_.inlierQ) {
        double cost = chi + b.logDetRatio;
        auto old = best.find(h.strawId);
        if (old == best.end() || cost < old->second.first)
          best[h.strawId] = {cost, h.id};
      }
    }
    std::vector<size_t> used;
    for (auto const& kv : best)
      used.push_back(kv.second.second);
    if (used.size() < cfg_.minInliers)
      return std::nullopt;

    // As in AgnosticHelixFinder::saveHelix, the weighted fit of hit time vs. z
    // supplies the seed time at z = 0. Here each point is a selected straw pulse.
    double sw = 0, sz = 0, szz = 0, st = 0, szt = 0;
    for (auto i : used) {
      auto const& h = strawHits->at(i);
      double wt = 1 / h.timeVar(), z = h.pos().z(), t = h.correctedTime();
      sw += wt;
      sz += wt * z;
      szz += wt * z * z;
      st += wt * t;
      szt += wt * z * t;
    }
    double det = sw * szz - sz * sz;
    if (!(det > 0))
      return std::nullopt;
    research::NativeHelixParameters p{model.cx,
                                      model.cy,
                                      model.radius(),
                                      1 / model.q,
                                      std::atan2(-model.b, model.a) - model.q * model.z0,
                                      (st * szz - szt * sz) / det,
                                      std::sqrt(szz / det)};
    auto seed = research::makeNativeHelixSeed(strawHits, std::move(used), p, cluster, tracker,
                                              directionSignificance_);

    // Repeat the circle and phi-z weighting from MergeHelices::findchisq so the
    // two chi2 values are available to filters before the merger runs.
    LsqSums4 xy, zphi;
    for (auto const& h : seed.hits()) {
      double dx = h.pos().x() - model.cx, dy = h.pos().y() - model.cy, r2 = dx * dx + dy * dy;
      if (!(r2 > 0))
        continue;
      double vn = dx * h.vDir().x() + dy * h.vDir().y(), c2 = std::min(1., vn * vn / r2),
             s2 = 1 - c2;
      double e2xy = h.uVar() * s2 + h.vVar() * c2, e2phi = h.uVar() * c2 + h.vVar() * s2;
      xy.addPoint(h.pos().x(), h.pos().y(), circleWeightScale_ / e2xy);
      zphi.addPoint(h.pos().z(), h.helixPhi(),
                    phiZWeightScale_ * model.radius() * model.radius() / e2phi);
    }
    seed._helix._chi2dXY = xy.chi2DofCircle();
    seed._helix._chi2dZPhi = zphi.chi2DofLine();
    if (!std::isfinite(seed._helix._chi2dXY) || !std::isfinite(seed._helix._chi2dZPhi))
      return std::nullopt;

    return seed;
  }

  //-----------------------------------------------------------------------------
  // check hit support and calo compatibility for the output seed
  //-----------------------------------------------------------------------------
  bool MixedCaloJointFinder::passesNecessaryOutputQuality(HelixSeed const& seed,
                                                      Calorimeter const& calo,
                                                      double offset) const {
    // check helix pitch, impact parameter, momentum and mean straw energy deposit
    auto const& hel = seed.helix();
    const float lambda = std::fabs(hel.lambda()),
                momentum = hel.momentum() * static_cast<float>(jointHelix::nominalMomentumPerMm),
                d0 = hel.rcent() - hel.radius();
    if (!(lambda >= targetMinPitch_ && lambda <= targetMaxPitch_ && d0 >= cfg_.targetD0Min &&
          d0 <= cfg_.targetD0Max &&
          momentum >= (hel.lambda() > 0 ? cfg_.targetMinPositiveMomentum
                                        : cfg_.targetMinNegativeMomentum) &&
          seed.hits().eDepAvg() <= outputMaxEDep_))
      return false;

    auto const quality = strawHelixQuality(seed, outputCoreMaxChi2_);
    if (!quality || quality->coreHits < outputMinCoreHits_ ||
        quality->reducedChi2 > outputMaxReducedChi2_)
      return false;

    // enough straw hits support the seed without a calorimeter match
    if (quality->hits >= outputSupportHits_)
      return true;
    auto cc = seed.caloCluster();
    if (cc.isNull() || !cc.isAvailable())
      return false;

    // for a shorter seed, compare the cluster to the helix at the same offset z used in seeding
    auto p = calo.mu2eToTracker(calo.diskToMu2e(cc->diskID(), cc->cog3Vector()));
    return research::calorimeterSpatialQ(hel.centerx(), hel.centery(), hel.radius(), hel.lambda(),
                                         hel.fz0(), p.x(), p.y(), p.z() - offset,
                                         outputCaloSigma_) <= outputCaloMaxChi2_;
  }

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::MixedCaloJointFinder)
