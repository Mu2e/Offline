#ifndef TrkPatRec_HelixSeedConsistency_hh
#define TrkPatRec_HelixSeedConsistency_hh

// Measured beta=1 downstream timing consistency. The input variance model is
// approximate; deltaQ is not asserted to have a calibrated chi-square law.
#include <cmath>
#include <limits>
#include <vector>

namespace mu2e {

  namespace research {

    struct TimedZMeasurement {
      double z, time, timeVar, zVar;
    };

    struct TimingDeltaQResult {
      bool valid = false;
      double predictedSlope = 0, freeSlope = 0, deltaQ = 0;
    };

    inline double calorimeterSpatialQ(double cx, double cy, double radius, double lambda,
                                      double phi0, double caloX, double caloY, double seedZ,
                                      double sigma) {
      if (!std::isfinite(cx) || !std::isfinite(cy) || !std::isfinite(radius) || !(radius > 0) ||
          !std::isfinite(lambda) || lambda == 0 || !std::isfinite(phi0) || !std::isfinite(caloX) ||
          !std::isfinite(caloY) || !std::isfinite(seedZ) || !(sigma > 0) || !std::isfinite(sigma))
        return std::numeric_limits<double>::infinity();
      const double phi = phi0 + seedZ / lambda;
      const double dx = cx + radius * std::cos(phi) - caloX,
                   dy = cy + radius * std::sin(phi) - caloY;
      return (dx * dx + dy * dy) / (sigma * sigma);
    }

    inline TimingDeltaQResult physicalTimingDeltaQ(std::vector<TimedZMeasurement> const& rows,
                                                   double radius, double lambda) {
      TimingDeltaQResult out;
      if (rows.size() < 3 || !std::isfinite(radius) || radius <= 0 || !std::isfinite(lambda) ||
          lambda == 0)
        return out;
      constexpr double speedOfLight = 299.792458; // mm/ns
      out.predictedSlope = std::sqrt(1. + (radius / lambda) * (radius / lambda)) / speedOfLight;
      double sw = 0, sz = 0, st = 0;
      for (auto const& r : rows) {
        const double variance = r.timeVar + out.predictedSlope * out.predictedSlope * r.zVar;
        if (!std::isfinite(r.z) || !std::isfinite(r.time) || !std::isfinite(r.timeVar) ||
            !std::isfinite(r.zVar) || r.timeVar < 0 || r.zVar < 0 || !(variance > 0) ||
            !std::isfinite(variance))
          return out;
        const double w = 1. / variance;
        sw += w;
        sz += w * r.z;
        st += w * r.time;
      }
      if (!(sw > 0) || !std::isfinite(sw))
        return out;
      const double zbar = sz / sw, tbar = st / sw;
      double szz = 0, szt = 0;
      for (auto const& r : rows) {
        const double variance = r.timeVar + out.predictedSlope * out.predictedSlope * r.zVar;
        const double w = 1. / variance, dz = r.z - zbar;
        szz += w * dz * dz;
        szt += w * dz * (r.time - tbar);
      }
      if (!(szz > 0) || !std::isfinite(szz) || !std::isfinite(szt))
        return out;
      out.freeSlope = szt / szz;
      // Equivalent to Q(fixed physical slope, fitted t0)-Q(fitted slope,t0),
      // computed without subtracting two large residual sums.
      const double ds = out.freeSlope - out.predictedSlope;
      out.deltaQ = szz * ds * ds;
      out.valid = std::isfinite(out.deltaQ);
      return out;
    }

  } // namespace research

} // namespace mu2e

#endif
