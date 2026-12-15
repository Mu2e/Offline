///////////////////////////////////////////////////////////////////////////////
// JointHelixFinder
// Fit the transverse circle and winding rate to straw hits in a time cluster.
// The seed search is in JointHelixFit.hh. For the stock APR seed, see
// AgnosticHelixFinder::saveHelix and the corresponding steps in makeSeed below.
///////////////////////////////////////////////////////////////////////////////

#include "Offline/TrkPatRec/inc/JointHelixFinder.hh"
#include "art/Framework/Core/ModuleMacros.h"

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

#include "Offline/DataProducts/inc/StrawId.hh"
#include <algorithm>
#include <complex>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <set>

namespace mu2e {

  //-----------------------------------------------------------------------------
  // constructor
  //-----------------------------------------------------------------------------
  JointHelixFinder::JointHelixFinder(Parameters const& p) :
      EDProducer{p}, rawTag_(p().rawHits()), phTag_(p().clusterHits()), tcTag_(p().timeClusters()),
      maxSeeds_(p().maxSeedsPerCluster()), caloSigma_(p().caloSigma()),
      directionSignificance_(p().directionSignificance()) {
    findMultipleHelices_ = p().findMultipleHelices();
    maxSharedHitFraction_ = p().maxSharedHitFraction();
    if (!(maxSharedHitFraction_ >= 0. && maxSharedHitFraction_ < 1.))
      throw cet::exception("RECO") << "maxSharedHitFraction must be in [0, 1)";
    pruneWindings_ = p().pruneWindings();
    gapStations_ = p().gapStations();
    minSeparatedStations_ = p().minSeparatedStations();
    if (minSeparatedStations_ == 0 || minSeparatedStations_ > StrawId::_nstations)
      throw cet::exception("BADCONFIG") << "minSeparatedStations must be within the tracker";
    cfg_.skipImpossibleSupport = p().skipImpossibleSupport();
    protectedRequireCalo_ = p().protectedRequireCalo();
    protectedMaxEDep_ = p().protectedMaxEDep();
    if (!std::isfinite(protectedMaxEDep_))
      throw cet::exception("RECO") << "ProtectedMaxEDepAvg must be finite (negative disables)";
    cfg_.targetKinematicBank = false;
    protectedEnabled_ = p().protectedEnabled();
    protectedAudit_ = p().protectedAudit();
    protectedViable_ = p().protectedViable();
    protectedMaxSeeds_ = p().protectedMaxSeeds();
    cfg_.auditInBandAliases = p().auditInBandAliases();
    viableOutputOnly_ = p().viableOutputOnly();
    outputSupportHits_ = p().outputSupportHits();
    cfg_.frequenciesPerSign = p().frequencies();
    if (cfg_.frequenciesPerSign < 2 || (pruneWindings_ && cfg_.frequenciesPerSign > 32))
      throw cet::exception("BADCONFIG") << "Need at least two winding rates; peak selection supports up to 32";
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
        throw cet::exception("RECO") << "JointHelixFinder requires finite positive search scales";
    if (!(std::isfinite(cfg_.refineStepDivisor) && cfg_.refineStepDivisor > 1 &&
          cfg_.minPt <= cfg_.maxPt && cfg_.qMin < cfg_.qMax && cfg_.aliasQMin < cfg_.aliasQMax &&
          cfg_.aliasOffsetFraction >= 0 && cfg_.aliasOffsetFraction < 1 && cfg_.randomSeed != 0))
      throw cet::exception("RECO") << "Invalid winding search, refinement, or sampling settings";
    for (double value : {cfg_.minMomentum, cfg_.maxMomentum, cfg_.targetMinPositiveMomentum,
                         cfg_.targetMinNegativeMomentum, static_cast<double>(outputMaxEDep_),
                         outputCoreMaxChi2_, outputMaxReducedChi2_, outputCaloMaxChi2_})
      if (!std::isfinite(value) || value < 0)
        throw cet::exception("RECO") << "JointHelixFinder requires finite nonnegative cuts";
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
    consumes<ComboHitCollection>(rawTag_);
    consumes<ComboHitCollection>(phTag_);
    consumes<TimeClusterCollection>(tcTag_);
    if (findMultipleHelices_) produces<TimeClusterCollection>("mixedStrawClusters");
    produces<HelixSeedCollection>();
  }

  // The initial broad scan fits x+iy = center + amplitude * exp(i*q*z).
  // Removing the two means eliminates the center. Both rotation signs are tested.
  static void chooseWindings(jointHelix::Config& cfg, bool prune, unsigned gapStations,
                             std::vector<jointHelix::Hit> const& hits) {
    if (!prune || hits.size() < 4) return;
    // Across a long gap the phase can advance by an unknown number of full turns.
    // Only count gaps bracketed by measurements, using physical station numbers.
    if (gapStations) {
      std::array<bool, StrawId::_nstations> occupied{};
      for (auto const& hit : hits)
        occupied.at(StrawId(hit.strawId).getStation()) = true;
      unsigned previous = occupied.size();
      for (unsigned i = 0; i < occupied.size(); ++i) {
        if (!occupied[i]) continue;
        if (previous < i && i - previous - 1 >= gapStations) return;
        previous = i;
      }
    }
    const unsigned sites = cfg.frequenciesPerSign;
    const double low = cfg.qMin, step = (cfg.qMax - low) / (sites - 1);
    using Complex = std::complex<double>;
    std::array<Complex, 32> phase{}, left{}, right{};
    Complex mean{};
    double meanZ = 0, minZ = hits.front().z, maxZ = minZ;
    for (auto const& h : hits) {
      mean += Complex(h.x, h.y);
      meanZ += h.z;
      minZ = std::min(minZ, h.z);
      maxZ = std::max(maxZ, h.z);
    }
    if (maxZ - minZ < 1.) return;
    const double n = hits.size();
    mean /= n;
    meanZ /= n;
    for (auto const& h : hits) {
      const double z = h.z - meanZ;
      Complex u = std::polar(1., low*z), advance = std::polar(1., step*z);
      const Complex w = Complex(h.x, h.y) - mean;
      for (unsigned i = 0; i < sites; ++i, u *= advance) {
        phase[i] += u;
        left[i] += std::conj(u)*w;
        right[i] += u*w;
      }
    }
    std::array<double, 32> score{};
    for (unsigned i = 0; i < sites; ++i)
      score[i] = std::max(std::norm(left[i]), std::norm(right[i])) /
                 std::max(1.e-12, n - std::norm(phase[i])/n);

    const unsigned best = std::max_element(score.begin(), score.begin() + sites) - score.begin();
    unsigned second = sites, shoulder = sites;
    for (unsigned i = 0; i < sites; ++i) {
      // Each neighborhood includes the adjacent bins. Keep the two neighborhoods disjoint.
      if (std::abs(int(i) - int(best)) < 3) continue;
      if (shoulder == sites || score[i] > score[shoulder]) shoulder = i;
      if ((i && score[i] < score[i-1]) || (i+1 < sites && score[i] < score[i+1])) continue;
      if (second == sites || score[i] > score[second]) second = i;
    }
    if (second == sites) second = shoulder;
    cfg.trialMask = 0;
    for (unsigned i = 0; i < sites; ++i)
      if (std::abs(int(i) - int(best)) <= 1 || (second < sites && std::abs(int(i) - int(second)) <= 1))
        cfg.trialMask |= 1u << i;
  }

  // Each seed points directly to its original straw-pulse collection.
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
  // Rank seeds before comparing raw measurements across the event.
  void JointHelixFinder::suppressSharedSeeds(HelixSeedCollection& seeds,
                                             Calorimeter const& calo, double offset) const {
    if (seeds.size() < 2) return;
    std::vector<size_t> order(seeds.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      return betterSupported(seeds[a], seeds[b]);
    });
    // A short straw-only seed can have more hits than a seed with a valid
    // calorimeter match. Give the supported seed first choice of their shared
    // pulses. Keep an unmatched seed if no better seed uses those pulses.
    std::stable_partition(order.begin(), order.end(), [&](size_t i) {
      auto const& seed = seeds[i];
      return seed.hits().size() >= outputSupportHits_ ||
             caloChi2(seed, calo, offset) <= outputCaloMaxChi2_;
    });

    std::vector<std::set<unsigned>> acceptedHits;
    std::vector<bool> keep(seeds.size(), false);
    for (size_t i : order) {
      auto hits = strawPulses(seeds[i]);
      bool shared = std::any_of(acceptedHits.begin(), acceptedHits.end(), [&](auto const& other) {
        size_t both = 0;
        for (auto hit : hits)
          both += other.count(hit);
        return both > maxSharedHitFraction_ * std::min(hits.size(), other.size());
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

  // A break in a track can leave a convincing helix on either side of the
  // break. Look for two spatially distinct crossings of the same tracker
  // plane, and require confirmation in another station. Use the closest pair
  // in a plane so one stray pulse cannot establish a second crossing there.
  static bool distinctCrossings(HelixSeed const& first, HelixSeed const& second, double minChi2,
                                unsigned requiredStations) {
    std::array<double, StrawId::_nplanes> closest;
    closest.fill(std::numeric_limits<double>::infinity());
    for (auto const& a : first.hits()) {
      unsigned plane = a.strawId().getPlane();
      for (auto const& b : second.hits()) {
        if (b.strawId().getPlane() != plane) continue;
        // Bring both measured points to the same z before comparing them.
        const double z = (a.pos().z() + b.pos().z()) / 2;
        auto pa = first.helix().position(z) - first.helix().position(a.pos().z());
        auto pb = second.helix().position(z) - second.helix().position(b.pos().z());
        const double dx = a.pos().x() + pa.x() - b.pos().x() - pb.x();
        const double dy = a.pos().y() + pa.y() - b.pos().y() - pb.y();
        auto addCov = [](ComboHit const& h, double& xx, double& xy, double& yy) {
          const auto u = h.uDir2D(), v = h.vDir2D();
          xx += h.uVar()*u.x()*u.x() + h.vVar()*v.x()*v.x();
          xy += h.uVar()*u.x()*u.y() + h.vVar()*v.x()*v.y();
          yy += h.uVar()*u.y()*u.y() + h.vVar()*v.y()*v.y();
        };
        double xx = 0, xy = 0, yy = 0;
        addCov(a, xx, xy, yy);
        addCov(b, xx, xy, yy);
        const double det = xx * yy - xy * xy;
        if (det > 0)
          closest[plane] = std::min(closest[plane], (yy*dx*dx - 2*xy*dx*dy + xx*dy*dy)/det);
      }
    }
    unsigned stations = 0;
    for (unsigned station = 0; station < StrawId::_nstations; ++station) {
      auto separated = [&](unsigned plane) {
        return std::isfinite(closest[plane]) && closest[plane] > minChi2;
      };
      if ((separated(2*station) || separated(2*station+1)) && ++stations >= requiredStations) return true;
    }
    return false;
  }

  static bool independentStraws(HelixSeed const& first, HelixSeed const& seed,
                                std::set<unsigned> const& claimed, jointHelix::Model const& m,
                                std::vector<jointHelix::Hit> const& hits, jointHelix::Config const& cfg,
                                double maxSharedHitFraction) {
    // An alternate winding fitted to the unused pulses can extrapolate back
    // to the first track. Require independent measured support on both fits.
    auto secondPulses = strawPulses(seed);
    auto sharedHits = [&](auto const& pulses, jointHelix::Model const& other) {
      size_t shared = 0;
      for (auto const& h : hits) {
        if (!pulses.count(h.id)) continue;
        shared += jointHelix::detail::hitChi2(h, other, cfg.propagateZ) < cfg.inlierQ;
      }
      return shared;
    };
    auto independent = [&](auto const& pulses, jointHelix::Model const& other) {
      auto shared = sharedHits(pulses, other);
      return pulses.size() - shared >= cfg.minInliers &&
             shared <= maxSharedHitFraction * pulses.size();
    };
    auto const& helix = first.helix();
    jointHelix::Model primary;
    primary.q = 1. / helix.lambda();
    primary.cx = helix.centerx();
    primary.cy = helix.centery();
    primary.a = helix.radius() * std::cos(helix.fz0());
    primary.b = -helix.radius() * std::sin(helix.fz0());
    if (!independent(claimed, m) || !independent(secondPulses, primary)) return false;
    // At the second candidate's winding, fit the first track's straws
    // alone. Check this alias only when it describes the first track.
    jointHelix::Model alias;
    alias.q = m.q;
    alias.z0 = m.z0;
    jointHelix::detail::Normal normal{};
    for (auto const& h : hits)
      if (claimed.count(h.id))
        jointHelix::detail::add(normal, jointHelix::detail::basis(h, alias.q, alias.z0, 0));
    return !jointHelix::detail::solve(normal, alias) || sharedHits(claimed, alias) < cfg.minInliers ||
           independent(secondPulses, alias);
  }

  void JointHelixFinder::produce(art::Event& artEvent) {
    auto strawHits = artEvent.getValidHandle<ComboHitCollection>(rawTag_);
    auto clusterHits = artEvent.getValidHandle<ComboHitCollection>(phTag_);
    auto timeClusters = artEvent.getValidHandle<TimeClusterCollection>(tcTag_);

    // A time cluster stores indices, not pointers. Two panel collections can
    // point to the same straws while assigning those indices differently.
    auto const& parents = timeClusters.provenance()->parents();
    if (std::find(parents.begin(), parents.end(), clusterHits.id()) == parents.end())
      throw cet::exception("RECO") << tcTag_ << " has no hit parent " << phTag_;

    // MergeTimeClusterHits reads several collections but writes raw indices.
    // For a direct panel input, the indexed collection must be unambiguous.
    if (clusterHits.id() != strawHits.id()) {
      auto const& type = clusterHits.provenance()->productDescription().producedClassName();
      for (auto id : parents) {
        auto desc = artEvent.getProductDescription(id);
        if (id != clusterHits.id() && desc && desc->producedClassName() == type)
          throw cet::exception("RECO") << tcTag_ << " has multiple hit parents; expected " << phTag_;
      }
    }

    auto output = std::make_unique<HelixSeedCollection>();
    auto protectedOutput = std::make_unique<HelixSeedCollection>();

    GeomHandle<Tracker> tracker;
    GeomHandle<DetectorSystem> ds;
    GeomHandle<BFieldManager> bf;
    GeomHandle<Calorimeter> calo;
    auto cfg = cfg_;
    cfg.bfieldConversion = jointHelix::momentumPerMmTesla *
                           std::abs(bf->getBField(ds->toMu2e(CLHEP::Hep3Vector(0, 0, 0))).z());
    if (!std::isfinite(cfg.bfieldConversion) || cfg.bfieldConversion <= 0)
      throw cet::exception("RECO") << "JointHelixFinder requires a finite nonzero axial field";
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
        if (clusterHitIndex >= clusterHits->size())
          throw cet::exception("RECO") << tcTag_ << " index " << clusterHitIndex << " outside " << phTag_;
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
      auto clusterConfig = cfg;
      chooseWindings(clusterConfig, pruneWindings_, gapStations_, hits);
      auto result = jointHelix::HelixSearch::find(clusterConfig, hits, anchor, protectedEnabled_,
                                                  protectedAudit_, protectedRequireCalo_);
      art::Ptr<TimeCluster> clusterPtr(timeClusters, clusterIndex);
      auto emitBank = [&](std::vector<jointHelix::Model> const& candidates, HelixSeedCollection& accepted,
                          unsigned limit, bool viableOnly, bool applyEnergyCut) {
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
          if (m.aliasDominated) continue;
          if (viableOnly) {
            if (!passesNecessaryOutputQuality(*seed, *calo, caloOffset)) continue;
            ++slotsUsed;
          }
          if (applyEnergyCut && protectedMaxEDep_ >= 0) {
            const double mean = seed->hits().eDepAvg();
            if (seed->hits().empty() || !std::isfinite(mean) || mean > protectedMaxEDep_) {
              continue;
            }
          }
          accepted.push_back(std::move(*seed));
        }
      };
      const auto firstInCluster = output->size();
      emitBank(result.ordinary, *output, maxSeeds_, viableOutputOnly_, false);
      if (protectedEnabled_)
        emitBank(result.protectedBank, *protectedOutput, protectedMaxSeeds_, protectedViable_, true);
      // The first and second ordinary searches share one limit per input
      // cluster. Protected alternatives have their own output and limit.
      const auto nSeeds = output->size() - firstInCluster;
      if (findMultipleHelices_ && nSeeds > 0 && nSeeds < maxSeeds_) {
        // Use the first fit with the strongest measured support, then rediscover
        // the winding on the remaining hits. A second winding of the first helix
        // does not supply independent evidence for a second particle.
        auto first = output->begin() + firstInCluster;
        auto best = std::min_element(first, output->end(), betterSupported);
        auto claimed = strawPulses(*best);
        std::set<unsigned> claimedStraws;
        for (auto const& h : best->hits()) claimedStraws.insert(h.strawId().asUint16());
        std::vector<jointHelix::Hit> remaining;
        for (auto const& h : hits)
          if (!claimedStraws.count(h.strawId)) remaining.push_back(h);
        if (remaining.size() >= cfg.minInliers) {
          auto nextConfig = cfg;
          chooseWindings(nextConfig, pruneWindings_, gapStations_, remaining);
          auto second = jointHelix::HelixSearch::find(nextConfig, remaining);
          std::optional<HelixSeed> bestSecond;
          for (auto const& m : second.ordinary) {
            if (m.aliasDominated) continue;
            auto seed = makeSeed(m, remaining, strawHits, clusterPtr, *tracker);
            if (!seed || !distinctCrossings(*best, *seed, cfg.inlierQ, minSeparatedStations_)) continue;
            if (!independentStraws(*best, *seed, claimed, m, hits, cfg, maxSharedHitFraction_))
              continue;
            if (viableOutputOnly_ && !passesNecessaryOutputQuality(*seed, *calo, caloOffset))
              continue;
            if (!bestSecond || betterSupported(*seed, *bestSecond))
              bestSecond = std::move(seed);
          }
          if (bestSecond)
            output->push_back(std::move(*bestSecond));
        }
      }
    }

    if (findMultipleHelices_) {
      suppressSharedSeeds(*output, *calo, caloOffset);

      // Two tracks can share a calorimeter measurement even when they came
      // from different time clusters. Only surviving ordinary seeds compete.
      auto ownClusters = std::make_unique<TimeClusterCollection>();
      auto pid = artEvent.getProductID<TimeClusterCollection>("mixedStrawClusters");
      auto getter = artEvent.productGetter(pid);
      std::map<art::Ptr<CaloCluster>, std::vector<size_t>> competitors;
      for (size_t i = 0; i < output->size(); ++i) {
        auto const& cc = output->at(i).caloCluster();
        if (cc.isNonnull() && cc.isAvailable()) competitors[cc].push_back(i);
      }
      for (auto const& entry : competitors) {
        auto const& indices = entry.second;
        if (indices.size() < 2) continue;
        // Preserve the strongest straw seed's anchor if no extrapolation is compatible.
        auto owner = *std::min_element(indices.begin(), indices.end(), [&](auto a, auto b) {
          return betterSupported(output->at(a), output->at(b));
        });
        double lowest = std::numeric_limits<double>::infinity();
        for (auto i : indices) {
          const double q = caloChi2(output->at(i), *calo, caloOffset);
          if (q <= outputCaloMaxChi2_ && q < lowest) {
            lowest = q;
            owner = i;
          }
        }
        for (auto i : indices) {
          if (i == owner) continue;
          auto& seed = output->at(i);
          // A short seed may have passed only because it had this cluster.
          // Mark it for removal before creating a straw-only time cluster.
          if (viableOutputOnly_) {
            auto quality = strawHelixQuality(seed, outputCoreMaxChi2_);
            if (!quality || quality->hits < outputSupportHits_) {
              seed._timeCluster = {};
              continue;
            }
          }
          TimeCluster strawOnly;
          auto ids = strawPulses(seed);
          strawOnly._strawHitIdxs.assign(ids.begin(), ids.end());
          strawOnly._nsh = ids.size();
          strawOnly._t0 = seed.t0();
          for (auto raw : ids) strawOnly._pos += strawHits->at(raw).pos();
          strawOnly._pos /= static_cast<float>(ids.size());
          seed._timeCluster = art::Ptr<TimeCluster>(pid, ownClusters->size(), getter);
          ownClusters->push_back(std::move(strawOnly));
        }
      }
      if (viableOutputOnly_)
        std::erase_if(*output, [](auto const& seed) { return seed.timeCluster().isNull(); });
      artEvent.put(std::move(ownClusters),"mixedStrawClusters");
    }
    artEvent.put(std::move(output));
    artEvent.put(std::move(protectedOutput), "protected");
  }

  //-----------------------------------------------------------------------------
  // construct the HelixSeed for one fitted winding hypothesis
  //-----------------------------------------------------------------------------
  std::optional<HelixSeed>
  JointHelixFinder::makeSeed(jointHelix::Model const& model,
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
      if (h.nStrawHits() != 1 || !std::isfinite(h.timeVar()) || h.timeVar() <= 0)
        throw cet::exception("RECO") << "Invalid raw straw measurement for native seed";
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
  bool JointHelixFinder::passesNecessaryOutputQuality(HelixSeed const& seed,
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

    return quality->hits >= outputSupportHits_ ||
           caloChi2(seed, calo, offset) <= outputCaloMaxChi2_;
  }

  // Use the same calorimeter extrapolation for the output cut, overlap
  // ranking and assignment of a cluster claimed by more than one track.
  double JointHelixFinder::caloChi2(HelixSeed const& seed, Calorimeter const& calo,
                                    double offset) const {
    auto const cc = seed.caloCluster();
    if (cc.isNull() || !cc.isAvailable())
      return std::numeric_limits<double>::infinity();

    auto const& hel = seed.helix();
    auto const p = calo.mu2eToTracker(calo.diskToMu2e(cc->diskID(), cc->cog3Vector()));
    return calorimeterSpatialQ(hel.centerx(), hel.centery(), hel.radius(), hel.lambda(),
                               hel.fz0(), p.x(), p.y(), p.z() - offset, outputCaloSigma_);
  }

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::JointHelixFinder)
