#ifndef TrkPatRec_StrawHelixQuality_hh
#define TrkPatRec_StrawHelixQuality_hh

#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include <algorithm>
#include <cmath>
#include <optional>

namespace mu2e {

  struct StrawHelixQuality {
    unsigned hits = 0;
    unsigned coreHits = 0;
    double reducedChi2 = 0;
  };

  // Measure the fit to individual straws. A combined hit or a singular covariance
  // makes this test undefined. Both the seed producer and the trigger use this score.
  inline std::optional<StrawHelixQuality> strawHelixQuality(HelixSeed const& seed,
                                                            double maxCoreChi2) {
    auto const& hel = seed.helix();
    StrawHelixQuality quality;
    double sum = 0;
    for (auto const& h : seed.hits()) {
      if (h.flag().hasAnyProperty(StrawHitFlag::outlier))
        continue;
      if (h.nStrawHits() != 1)
        return std::nullopt;
      const double z = h.pos().z(), phi = hel.circleAzimuth(z), q = 1. / hel.lambda(),
                   tx = -hel.radius() * q * std::sin(phi), ty = hel.radius() * q * std::cos(phi);

      // rotate the straw measurement covariance into tracker coordinates
      auto u = h.uDir(), v = h.vDir(), w = h.wDir();
      auto cov = [&](double ua, double ub, double va, double vb, double wa, double wb) {
        return h.uVar() * ua * ub + h.vVar() * va * vb + h.wVar() * wa * wb;
      };
      double xx = cov(u.x(), u.x(), v.x(), v.x(), w.x(), w.x()),
             xy = cov(u.x(), u.y(), v.x(), v.y(), w.x(), w.y()),
             yy = cov(u.y(), u.y(), v.y(), v.y(), w.y(), w.y());
      const double xz = cov(u.x(), u.z(), v.x(), v.z(), w.x(), w.z()),
                   yz = cov(u.y(), u.z(), v.y(), v.z(), w.y(), w.z()),
                   zz = cov(u.z(), u.z(), v.z(), v.z(), w.z(), w.z());
      // propagate the z uncertainty into x and y using the local helix slopes
      xx += tx * tx * zz - 2 * tx * xz;
      xy += tx * ty * zz - tx * yz - ty * xz;
      yy += ty * ty * zz - 2 * ty * yz;
      const double det = xx * yy - xy * xy;
      if (!(xx > 0 && yy > 0 && det > 0))
        return std::nullopt;

      // weight the transverse residual by its covariance to get this hit's chi2
      auto p = hel.position(z);
      const double dx = p.x() - h.pos().x(), dy = p.y() - h.pos().y(),
                   chi = (yy * dx * dx - 2 * xy * dx * dy + xx * dy * dy) / det;
      if (!std::isfinite(chi))
        return std::nullopt;
      ++quality.hits;
      sum += std::max(0., chi);
      if (chi <= maxCoreChi2)
        ++quality.coreHits;
    }
    if (quality.hits == 0) return std::nullopt;
    // Each straw supplies two transverse coordinates to the five-parameter helix.
    quality.reducedChi2 = sum / std::max(1., 2. * quality.hits - 5.);
    return quality;
  }

} // namespace mu2e

#endif
