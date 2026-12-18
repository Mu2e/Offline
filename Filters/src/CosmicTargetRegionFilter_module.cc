// Pass cosmic events that can reach the stopping-target region: an event passes
// when a generated particle of the listed PDG codes (the CRY muons), followed as
// a straight line from its start point along its momentum (forward only), comes
// within a margin of the region, a solid cylinder of given radius parallel to
// the z axis between zMin and zMax (Mu2e frame). Placed after the cosmic
// resampler, it lets Geant4 skip the draws that cannot reach the region.
//
// The distance from the ray to the region is a convex function of the path
// length, so it is minimized exactly by a golden-section search.
//
// Yuri Oksuzian, 2026

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

#include "art/Framework/Core/EDFilter.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "canvas/Utilities/InputTag.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "Offline/MCDataProducts/inc/GenParticle.hh"

namespace mu2e {

  class CosmicTargetRegionFilter : public art::EDFilter {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag> genParticles{Name("genParticles"), Comment("GenParticleCollection to test")};
      fhicl::Sequence<int> pdgIds{Name("pdgIds"), Comment("PDG codes of the particles to test (both signs listed explicitly)")};
      fhicl::Atom<double> axisX{Name("axisX"), Comment("Region axis x, Mu2e frame (mm)")};
      fhicl::Atom<double> axisY{Name("axisY"), Comment("Region axis y, Mu2e frame (mm)")};
      fhicl::Atom<double> radius{Name("radius"), Comment("Region radius (mm)")};
      fhicl::Atom<double> zMin{Name("zMin"), Comment("Region upstream end, Mu2e frame (mm)")};
      fhicl::Atom<double> zMax{Name("zMax"), Comment("Region downstream end, Mu2e frame (mm)")};
      fhicl::Atom<double> margin{Name("margin"), Comment("Pass if the ray comes within this distance of the region (mm)")};
      fhicl::Atom<int> diagLevel{Name("diagLevel"), Comment("1: print run subrun event, closest distance and decision for every event"), 0};
    };
    using Parameters = art::EDFilter::Table<Config>;

    explicit CosmicTargetRegionFilter(const Parameters& conf);
    bool filter(art::Event& event) override;
    void endJob() override;

  private:
    double distance(const GenParticle& gp) const;

    art::InputTag genTag_;
    std::vector<int> pdgIds_;
    double axisX_, axisY_, radius_, zMin_, zMax_, margin_;
    int diagLevel_;
    unsigned long nEvents_ = 0, nPassed_ = 0;
  };

  CosmicTargetRegionFilter::CosmicTargetRegionFilter(const Parameters& conf)
    : art::EDFilter{conf}
    , genTag_(conf().genParticles())
    , pdgIds_(conf().pdgIds())
    , axisX_(conf().axisX())
    , axisY_(conf().axisY())
    , radius_(conf().radius())
    , zMin_(conf().zMin())
    , zMax_(conf().zMax())
    , margin_(conf().margin())
    , diagLevel_(conf().diagLevel())
  {
    if (pdgIds_.empty()) {
      throw cet::exception("BADCONFIG") << "CosmicTargetRegionFilter: pdgIds is empty, so no particle would be tested\n";
    }
    if (!(radius_ > 0.) || !(zMax_ > zMin_) || !(margin_ >= 0.)) {
      throw cet::exception("BADCONFIG") << "CosmicTargetRegionFilter: need radius > 0, zMax > zMin and margin >= 0\n";
    }
  }

  // Closest distance between the forward ray of the particle and the region.
  double CosmicTargetRegionFilter::distance(const GenParticle& gp) const {
    const CLHEP::Hep3Vector p3 = gp.momentum().vect();
    if (p3.mag2() <= 0.) return std::numeric_limits<double>::infinity();
    const CLHEP::Hep3Vector u = p3.unit();
    const double x0 = gp.position().x() - axisX_;
    const double y0 = gp.position().y() - axisY_;
    const double z0 = gp.position().z();

    auto dist = [&](double t) {
      const double x = x0 + t * u.x(), y = y0 + t * u.y(), z = z0 + t * u.z();
      const double dr = std::max(std::hypot(x, y) - radius_, 0.);
      const double dz = std::max({zMin_ - z, z - zMax_, 0.});
      return std::hypot(dr, dz);
    };

    // The region lies inside a sphere of radius S around its centre c. The
    // minimum is at most dist(0) <= |start - c|, and dist(t) >= |t - tc| - S
    // with tc <= |start - c|, so it lies in [0, 2|start - c| + S].
    const double zc = 0.5 * (zMin_ + zMax_);
    const double S = std::hypot(radius_, 0.5 * (zMax_ - zMin_));
    double a = 0., b = 2. * std::sqrt(x0 * x0 + y0 * y0 + (z0 - zc) * (z0 - zc)) + S;

    const double g = 0.5 * (std::sqrt(5.) - 1.);
    double c = b - g * (b - a), d = a + g * (b - a);
    double fc = dist(c), fd = dist(d);
    while (b - a > 1e-3) { // mm
      if (fc <= fd) { b = d; d = c; fd = fc; c = b - g * (b - a); fc = dist(c); }
      else          { a = c; c = d; fc = fd; d = a + g * (b - a); fd = dist(d); }
    }
    return std::min({fc, fd, dist(0.)});
  }

  bool CosmicTargetRegionFilter::filter(art::Event& event) {
    const auto& gens = *event.getValidHandle<GenParticleCollection>(genTag_);
    double dmin = std::numeric_limits<double>::infinity();
    for (const auto& gp : gens) {
      if (std::find(pdgIds_.begin(), pdgIds_.end(), static_cast<int>(gp.pdgId())) == pdgIds_.end()) continue;
      dmin = std::min(dmin, distance(gp));
    }
    const bool passed = dmin <= margin_;
    ++nEvents_;
    if (passed) ++nPassed_;
    if (diagLevel_ > 0) {
      std::cout << "CosmicTargetRegionFilter " << event.run() << " " << event.subRun() << " " << event.event() << " "
                << std::setprecision(10) << dmin << " " << passed << "\n";
    }
    return passed;
  }

  void CosmicTargetRegionFilter::endJob() {
    mf::LogInfo("Summary") << "CosmicTargetRegionFilter: passed " << nPassed_ << " / " << nEvents_ << " events\n";
  }

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::CosmicTargetRegionFilter)
