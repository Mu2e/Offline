// A short synthetic helix tests both signs with refinement deliberately disabled.
#include "Offline/TrkPatRec/inc/JointHelixFit.hh"
#include <stdexcept>

using namespace mu2e::jointHelix;

bool vetoed(int sign, double aliasLimit) {
  Config c{};
  c.qMin = c.eligibleQMin = 0.0124;
  c.qMax = c.eligibleQMax = 0.013;
  c.frequenciesPerSign = 2;
  c.trialMask = 1;
  c.minRadius = 100;
  c.maxRadius = 500;
  c.maxMomentum = 400;
  c.bfieldConversion = 0.3;
  c.looseMinRadiusScale = 0.5;
  c.looseMaxRadiusScale = c.looseCenterScale = 2;
  c.probeHits = c.maxHits = 12;
  c.minInliers = 8;
  c.perFrequency = c.modeBank = 2;
  c.coarseSigmaDivisor = 4;
  c.coarseCap = c.nativeCap = c.inlierQ = 25;
  c.aliasCheck = true;
  c.aliasCheckModes = 2;
  c.aliasFactors = {2.};
  c.aliasMinSharedFraction = 0.5;
  c.aliasMinDeltaCost = 1;
  c.aliasQMin = 0.00075;
  c.aliasQMax = aliasLimit;
  c.aliasSigma = 15;
  c.aliasOffsetFraction = 0.04;

  // At this spacing the two windings agree modulo a full turn. A small
  // alternating shift makes the faster winding a better fit to the hits.
  const double q = sign * c.qMin;
  const double faster = 2 * q * (1 + c.aliasOffsetFraction);
  std::vector<Hit> hits;
  for (unsigned i = 0; i < 12; ++i) {
    Hit h;
    h.id = i;
    h.z = i * CLHEP::twopi / std::abs(faster - q) + (i%2 ? 0.5 : -0.5);
    h.x = 250 * std::cos(faster * h.z);
    h.y = 250 * std::sin(faster * h.z);
    hits.push_back(h);
  }
  auto result = HelixSearch::find(c, hits);
  for (auto const& m : result.ordinary)
    if (m.q == q) return m.aliasDominated;
  throw std::runtime_error("original winding missing");
}

int main() {
  for (int sign : {-1, 1}) {
    if (vetoed(sign, 0.025)) throw std::runtime_error("out-of-range winding vetoed seed");
    if (!vetoed(sign, 0.026)) throw std::runtime_error("valid competing winding ignored");
  }
}
