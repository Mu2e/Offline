#ifndef TrkPatRec_NativeHelixSeedAdapter_hh
#define TrkPatRec_NativeHelixSeedAdapter_hh

// Construct a HelixSeed with the original straw-hit indices and time-cluster pointer.
#include "Offline/Mu2eUtilities/inc/HelixTool.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "CLHEP/Units/PhysicalConstants.h"
#include "art/Framework/Principal/Handle.h"
#include "cetlib_except/exception.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace mu2e {

  namespace research {

    struct NativeHelixParameters {
      double cx, cy, radius, lambda, phiAtZ0, t0, t0Error;
    };

    inline HelixSeed makeNativeHelixSeed(art::ValidHandle<ComboHitCollection> const& rawHandle,
                                         std::vector<size_t> rawIndices,
                                         NativeHelixParameters const& p,
                                         art::Ptr<TimeCluster> const& tc,
                                         Tracker const& nominalTracker,
                                         float directionSignificance) {
      auto const& raw = *rawHandle;
      if (raw.level() != StrawIdMask::uniquestraw || tc.isNull())
        throw cet::exception("RECO")
            << "Native seeder requires raw uniquestraw hits and a valid TimeCluster";
      for (auto value : {p.cx, p.cy, p.radius, p.lambda, p.phiAtZ0, p.t0, p.t0Error})
        if (!std::isfinite(value))
          throw cet::exception("RECO") << "Nonfinite native helix parameter";
      if (p.radius <= 0 || p.lambda == 0 || p.t0Error <= 0 || rawIndices.empty())
        throw cet::exception("RECO") << "Degenerate native helix seed";
      std::sort(rawIndices.begin(), rawIndices.end());
      rawIndices.erase(std::unique(rawIndices.begin(), rawIndices.end()), rawIndices.end());
      for (auto i : rawIndices) {
        if (i >= raw.size() || i > std::numeric_limits<uint16_t>::max())
          throw cet::exception("RECO")
              << "Native raw hit index exceeds source/parent representation";
        if (raw[i].nStrawHits() != 1 || raw[i].timeVar() <= 0 || !std::isfinite(raw[i].timeVar()))
          throw cet::exception("RECO") << "Invalid raw straw measurement for native seed";
      }
      // Existing HelixTool nLoops uses the first/last hit rather than z extrema.
      std::stable_sort(rawIndices.begin(), rawIndices.end(),
                       [&](size_t a, size_t b) { return raw[a].pos().z() > raw[b].pos().z(); });
      // Use the HelixSeed conventions of AgnosticHelixFinder::saveHelix for
      // t0, the time-cluster pointer, and the circle and pitch parameters.
      HelixSeed seed;
      seed._timeCluster = tc;
      seed._t0 = TrkT0(p.t0, p.t0Error);
      seed._hhits.setParent(rawHandle);
      seed._helix._rcent = std::hypot(p.cx, p.cy);
      seed._helix._fcent = std::atan2(p.cy, p.cx);
      seed._helix._radius = p.radius;
      seed._helix._lambda = p.lambda;
      seed._helix._fz0 = std::remainder(p.phiAtZ0, CLHEP::twopi);
      seed._helix._helicity = Helicity(static_cast<float>(p.lambda));
      // Leave missing chi2 values undefined until the producer computes them.
      seed._helix._chi2dXY = std::numeric_limits<float>::quiet_NaN();
      seed._helix._chi2dZPhi = std::numeric_limits<float>::quiet_NaN();
      for (auto i : rawIndices) {
        ComboHit hit;
        hit.init(raw[i], i); // copy actual measurement; rewrite only parent navigation.
        const double measured = std::atan2(hit.pos().y() - p.cy, hit.pos().x() - p.cx);
        const double predicted = p.phiAtZ0 + hit.pos().z() / p.lambda;
        // Choose the turn nearest the predicted azimuth so phi is continuous through each winding.
        hit._hphi = measured + CLHEP::twopi * std::round((predicted - measured) / CLHEP::twopi);
        seed._hhits.push_back(std::move(hit));
      }
      seed._eDepAvg = seed._hhits.eDepAvg();
      seed._status.merge(TrkFitFlag::helixOK);
      // Repeat the HelixTool direction estimate from AgnosticHelixFinder::saveHelix.
      HelixTool tool(&seed, &nominalTracker);
      float slope = 0, error = 0, chi2 = 0;
      tool.dirOfProp(slope, error, chi2);
      if (std::isfinite(slope) && std::isfinite(error) && error > 0 && std::isfinite(chi2)) {
        seed._recoDir = HelixRecoDir(slope, error, chi2);
        seed._propDir = seed._recoDir.predictDirection(directionSignificance);
      } else {
        seed._recoDir = HelixRecoDir();
        seed._propDir = TrkFitDirection::FitDirection::unknown;
      }
      // Check that KinKal can recover the original straw hits in the seed order.
      ComboHitCollection::SHIV resolved;
      auto const* parent = seed._hhits.fillStrawHitIndices(resolved, StrawIdMask::uniquestraw);
      if (parent != &raw || resolved.size() != rawIndices.size())
        throw cet::exception("RECO") << "Native seed failed raw measurement provenance check";
      for (size_t j = 0; j < resolved.size(); ++j)
        if (resolved[j] != rawIndices[j])
          throw cet::exception("RECO") << "Native seed changed raw hit identity";
      return seed;
    }

  } // namespace research

} // namespace mu2e

#endif
