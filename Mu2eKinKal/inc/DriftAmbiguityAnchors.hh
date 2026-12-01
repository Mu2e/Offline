#ifndef Mu2eKinKal_DriftAmbiguityAnchors_hh
#define Mu2eKinKal_DriftAmbiguityAnchors_hh

#include "Offline/Mu2eKinKal/inc/KKStrawHit.hh"
#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <optional>
#include <vector>

namespace mu2e {

  namespace driftAmbiguity {

    struct Anchor {
      unsigned raw = 0;
      double z = 0, score = 0;
    };

    struct Pair {
      Anchor first, second;
      double score = 0;
    };

    // Choose two separated wire hits with well-measured drift radii. Their left/right
    // assignments define the four hypotheses tried by the fallback fit.
    template <class TRACK> std::optional<Pair> choose(TRACK const& track, double minAnchorDeltaZ) {
      std::vector<Anchor> hits;
      double zmin = std::numeric_limits<double>::infinity(), zmax = -zmin;
      const double effectiveRadius = std::sqrt(3. * DriftInfo::maxdvar_);
      for (auto const& hit : track.strawHits()) {
        if (!hit->active() || !hit->hitState().wireConstraint())
          continue;
        try {
          auto ca = hit->unbiasedClosestApproach();
          if (!ca.usable())
            continue;
          auto drift = hit->fillDriftInfo(ca);
          double r = drift.rDrift_, uv = drift.unsignedDriftVar(), dv = ca.tpData().docaVar();
          if (!(std::isfinite(r) && std::isfinite(uv) && std::isfinite(dv) && r > 0 &&
                r < effectiveRadius && uv > 0 && dv >= 0))
            continue;
          double z = hit->hit().pos().z(), score = r * r / (uv + dv);
          if (!std::isfinite(z) || !std::isfinite(score))
            continue;
          hits.push_back({unsigned(hit->strawHitIndex()), z, score});
          zmin = std::min(zmin, z);
          zmax = std::max(zmax, z);
        } catch (std::exception const&) {
          continue;
        }
      }
      const double zSpan = zmax - zmin;
      if (hits.size() < 2 || zSpan <= 0 || zSpan < minAnchorDeltaZ)
        return std::nullopt;
      std::optional<Pair> best;
      for (std::size_t i = 0; i < hits.size(); ++i)
        for (std::size_t j = i + 1; j < hits.size(); ++j) {
          auto a = hits[i], b = hits[j];
          if (a.raw == b.raw || std::abs(a.z - b.z) < minAnchorDeltaZ)
            continue;
          if (a.raw > b.raw)
            std::swap(a, b);
          // Each hit is scored by its squared drift radius divided by its variance
          // including the track approach uncertainty. Rank the pair by its weaker
          // hit and the fraction of the available z span it covers.
          double score = std::min(a.score, b.score) * std::abs(a.z - b.z) / zSpan;
          if (!best || score > best->score ||
              (score == best->score &&
               (a.raw < best->first.raw || (a.raw == best->first.raw && b.raw < best->second.raw))))
            best = Pair{a, b, score};
        }
      return best;
    }

  } // namespace driftAmbiguity

} // namespace mu2e

#endif
