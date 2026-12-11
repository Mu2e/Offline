///////////////////////////////////////////////////////////////////////////////
// JointHelixProducer
// Fit the transverse circle and winding rate to straw hits in a time cluster.
// The seed search is in JointHelixFit.hh. For the stock APR seed, see
// AgnosticHelixFinder::saveHelix and the corresponding steps in makeSeed below.
///////////////////////////////////////////////////////////////////////////////

#include "Offline/TrkPatRec/inc/JointHelixProducer.hh"

#include "Offline/TrkPatRec/inc/HelixSeedConsistency.hh"
#include "Offline/Mu2eUtilities/inc/HelixTool.hh"
#include "CLHEP/Units/PhysicalConstants.h"
#include "Offline/TrkPatRec/inc/StrawHelixQuality.hh"

#include "cetlib_except/exception.h"

#include "Offline/BFieldGeom/inc/BFieldManager.hh"
#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/GeometryService/inc/DetectorSystem.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"

#include "Offline/RecoDataProducts/inc/CaloCluster.hh"

#include "Offline/Mu2eUtilities/inc/LsqSums4.hh"

#include <complex>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <set>

namespace mu2e {

  //-----------------------------------------------------------------------------
  // constructor
  //-----------------------------------------------------------------------------
  JointHelixProducer::JointHelixProducer(Parameters const& p, bool saveStrawClusters) :
      EDProducer{p}, rawTag_(p().rawHits()), phTag_(p().clusterHits()), tcTag_(p().timeClusters()),
      maxSeeds_(p().maxSeedsPerCluster()), caloSigma_(p().caloSigma()),
      directionSignificance_(p().directionSignificance()) {
    if (p().bankMode() != 0)
      throw cet::exception("RECO") << "Dual-bank default output must retain legacy bankMode0";
    if (p().fitMixedPair())
      throw cet::exception("CONFIG") << "fitMixedPair requested the retired experimental simultaneous fit";
    findMultipleHelices_ = p().findMultipleHelices();
    saveStrawClusters_ = saveStrawClusters || findMultipleHelices_;
    maxSharedHitFraction_ = p().maxSharedHitFraction();
    if (!(maxSharedHitFraction_ >= 0. && maxSharedHitFraction_ < 1.))
      throw cet::exception("RECO") << "maxSharedHitFraction must be in [0, 1)";
    adaptiveMode_ = p().adaptiveMode();
    cfg_.skipImpossibleSupport = p().skipImpossibleSupport();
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
        throw cet::exception("RECO") << "JointHelixProducer requires finite positive search scales";
    if (!(std::isfinite(cfg_.refineStepDivisor) && cfg_.refineStepDivisor > 1 &&
          cfg_.minPt <= cfg_.maxPt && cfg_.qMin < cfg_.qMax && cfg_.aliasQMin < cfg_.aliasQMax &&
          cfg_.aliasOffsetFraction >= 0 && cfg_.aliasOffsetFraction < 1 && cfg_.randomSeed != 0))
      throw cet::exception("RECO") << "Invalid winding search, refinement, or sampling settings";
    for (double value : {cfg_.minMomentum, cfg_.maxMomentum, cfg_.targetMinPositiveMomentum,
                         cfg_.targetMinNegativeMomentum, static_cast<double>(outputMaxEDep_),
                         outputCoreMaxChi2_, outputMaxReducedChi2_, outputCaloMaxChi2_})
      if (!std::isfinite(value) || value < 0)
        throw cet::exception("RECO") << "JointHelixProducer requires finite nonnegative cuts";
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
    if (saveStrawClusters_) produces<TimeClusterCollection>("mixedStrawClusters");
    produces<HelixSeedCollection>();
  }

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

  void JointHelixProducer::produce(art::Event& artEvent) {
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
      auto result = jointHelix::HelixSearch::find(clusterConfig, hits, anchor, protectedEnabled_,
                                                  protectedAudit_, protectedRequireCalo_);
      art::Ptr<TimeCluster> clusterPtr(timeClusters, clusterIndex);
      auto emitBank = [&](std::vector<jointHelix::Model> const& candidates, HelixSeedCollection& accepted,
                          HelixSeedCollection& aliasRejected, HelixSeedCollection& qualityRejected,
                          unsigned limit, bool viableOnly, HelixSeedCollection* energyRejected) {
        unsigned slotsUsed = 0;
        for (auto const& m : candidates) {
          if (slotsUsed >= limit)
            break;
          auto seed = makeSeed(m, hits, strawHits, clusterPtr, *tracker);
          if (!seed)
            continue;

          // Count rejected seeds against the limit unless the profile reserves
          // slots for viable fits. The energy cut is applied after assigning a slot.
          if (!viableOnly) ++slotsUsed;
          if (m.aliasDominated) {
            aliasRejected.push_back(std::move(*seed));
            continue;
          }
          if (viableOnly) {
            if (!passesNecessaryOutputQuality(*seed, *calo, caloOffset)) {
              qualityRejected.push_back(std::move(*seed));
              continue;
            }
            ++slotsUsed;
          }
          if (energyRejected && protectedMaxEDep_ >= 0) {
            const double mean = seed->hits().eDepAvg();
            if (seed->hits().empty() || !std::isfinite(mean) || mean > protectedMaxEDep_) {
              energyRejected->push_back(std::move(*seed));
              continue;
            }
          }
          accepted.push_back(std::move(*seed));
        }
      };
      const auto firstInCluster = output->size();
      emitBank(result.ordinary, *output, *rejected, *outputRejected, maxSeeds_, viableOutputOnly_,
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
          auto second = jointHelix::HelixSearch::find(nextConfig, remaining);
          std::optional<HelixSeed> bestSecond;
          for (auto const& m : second.ordinary) {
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
    }

    if (findMultipleHelices_) suppressSharedSeeds(*output, maxSharedHitFraction_);
    if (saveStrawClusters_) {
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
          if (i == owner) continue;
          TimeCluster strawOnly;
          auto ids=strawPulses(seed);
          strawOnly._strawHitIdxs.assign(ids.begin(),ids.end());
          strawOnly._nsh=ids.size();
          strawOnly._t0=seed.t0();
          for (auto raw : ids) strawOnly._pos+=strawHits->at(raw).pos();
          strawOnly._pos/=static_cast<float>(ids.size());
          seed._timeCluster=art::Ptr<TimeCluster>(pid,ownClusters->size(),getter);
          ownClusters->push_back(std::move(strawOnly));
        }
      }
      artEvent.put(std::move(ownClusters),"mixedStrawClusters");
    }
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
  JointHelixProducer::makeSeed(jointHelix::Model const& model,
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
    const double radius = model.radius();
    const double pitch = 1 / model.q;
    const double phiAtZ0 = std::atan2(-model.b, model.a) - model.q * model.z0;
    const double t0 = (st * szz - szt * sz) / det;
    const double t0Error = std::sqrt(szz / det);
    auto const& raw = *strawHits;
    if (raw.level() != StrawIdMask::uniquestraw || cluster.isNull())
      throw cet::exception("RECO")
          << "Native seeder requires raw uniquestraw hits and a valid TimeCluster";
    for (auto value : {model.cx, model.cy, radius, pitch, phiAtZ0, t0, t0Error})
      if (!std::isfinite(value))
        throw cet::exception("RECO") << "Nonfinite native helix parameter";
    if (radius <= 0 || pitch == 0 || t0Error <= 0 || used.empty())
      throw cet::exception("RECO") << "Degenerate native helix seed";
    std::sort(used.begin(), used.end());
    used.erase(std::unique(used.begin(), used.end()), used.end());
    for (auto i : used) {
      if (i >= raw.size() || i > std::numeric_limits<uint16_t>::max())
        throw cet::exception("RECO")
            << "Native raw hit index exceeds source/parent representation";
      if (raw[i].nStrawHits() != 1 || raw[i].timeVar() <= 0 || !std::isfinite(raw[i].timeVar()))
        throw cet::exception("RECO") << "Invalid raw straw measurement for native seed";
    }
    // Existing HelixTool nLoops uses the first/last hit rather than z extrema.
    std::stable_sort(used.begin(), used.end(),
                     [&](size_t a, size_t b) { return raw[a].pos().z() > raw[b].pos().z(); });
    // Use the HelixSeed conventions of AgnosticHelixFinder::saveHelix for
    // t0, the time-cluster pointer, and the circle and pitch parameters.
    HelixSeed seed;
    seed._timeCluster = cluster;
    seed._t0 = TrkT0(t0, t0Error);
    seed._hhits.setParent(strawHits);
    seed._helix._rcent = std::hypot(model.cx, model.cy);
    seed._helix._fcent = std::atan2(model.cy, model.cx);
    seed._helix._radius = radius;
    seed._helix._lambda = pitch;
    seed._helix._fz0 = std::remainder(phiAtZ0, CLHEP::twopi);
    seed._helix._helicity = Helicity(static_cast<float>(pitch));
    // Leave missing chi2 values undefined until the producer computes them.
    seed._helix._chi2dXY = std::numeric_limits<float>::quiet_NaN();
    seed._helix._chi2dZPhi = std::numeric_limits<float>::quiet_NaN();
    for (auto i : used) {
      ComboHit hit;
      hit.init(raw[i], i); // copy actual measurement; rewrite only parent navigation.
      const double measured = std::atan2(hit.pos().y() - model.cy, hit.pos().x() - model.cx);
      const double predicted = phiAtZ0 + hit.pos().z() / pitch;
      // Choose the turn nearest the predicted azimuth so phi is continuous through each winding.
      hit._hphi = measured + CLHEP::twopi * std::round((predicted - measured) / CLHEP::twopi);
      seed._hhits.push_back(std::move(hit));
    }
    seed._eDepAvg = seed._hhits.eDepAvg();
    seed._status.merge(TrkFitFlag::helixOK);
    // Repeat the HelixTool direction estimate from AgnosticHelixFinder::saveHelix.
    HelixTool tool(&seed, &tracker);
    float slope = 0, error = 0, chi2 = 0;
    tool.dirOfProp(slope, error, chi2);
    if (std::isfinite(slope) && std::isfinite(error) && error > 0 && std::isfinite(chi2)) {
      seed._recoDir = HelixRecoDir(slope, error, chi2);
      seed._propDir = seed._recoDir.predictDirection(directionSignificance_);
    } else {
      seed._recoDir = HelixRecoDir();
      seed._propDir = TrkFitDirection::FitDirection::unknown;
    }
    // Check that KinKal can recover the original straw hits in the seed order.
    ComboHitCollection::SHIV resolved;
    auto const* parent = seed._hhits.fillStrawHitIndices(resolved, StrawIdMask::uniquestraw);
    if (parent != &raw || resolved.size() != used.size())
      throw cet::exception("RECO") << "Native seed failed raw measurement provenance check";
    for (size_t j = 0; j < resolved.size(); ++j)
      if (resolved[j] != used[j])
        throw cet::exception("RECO") << "Native seed changed raw hit identity";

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
  bool JointHelixProducer::passesNecessaryOutputQuality(HelixSeed const& seed,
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
