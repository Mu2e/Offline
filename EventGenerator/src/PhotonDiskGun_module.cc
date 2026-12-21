// Generates one photon per event moving along +z, from a point drawn uniformly over a disk
// in the xy plane. Approximates a distant source illuminating an aperture, e.g. an STM SSC
// bore lit by the stopping target ~30 m upstream.
// Based on PhotonGun.
// Original author: Yongyi Wu

// stdlib includes
#include <cmath>

// art includes
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/SubRun.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"

// exception handling
#include "cetlib_except/exception.h"

// fhicl includes
#include "fhiclcpp/types/Atom.h"

// Offline includes
#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/MCDataProducts/inc/GenId.hh"
#include "Offline/MCDataProducts/inc/GenParticle.hh"
#include "Offline/MCDataProducts/inc/SpectrumConfig.hh"
#include "Offline/SeedService/inc/SeedService.hh"

// CLHEP includes
#include "CLHEP/Random/RandFlat.h"
#include "CLHEP/Units/PhysicalConstants.h"
#include "CLHEP/Vector/LorentzVector.h"
#include "CLHEP/Vector/ThreeVector.h"

namespace mu2e {
  class PhotonDiskGun : public art::EDProducer {
  public:
    using Name=fhicl::Name;
    using Comment=fhicl::Comment;
    struct Config {
      fhicl::Atom<double> x{ Name("x"), Comment("x of the disk center (mm)")};
      fhicl::Atom<double> y{ Name("y"), Comment("y of the disk center (mm)")};
      fhicl::Atom<double> z{ Name("z"), Comment("z of the disk, which lies in the xy plane (mm)")};
      fhicl::Atom<double> radius{ Name("radius"), Comment("Disk radius (mm)")};
      fhicl::Atom<double> E{ Name("E"), Comment("Photon energy (MeV)")};
    };
    using Parameters = art::EDProducer::Table<Config>;
    explicit PhotonDiskGun(const Parameters& conf);
    virtual void produce(art::Event& event) override;
    virtual void endSubRun(art::SubRun& sr) override;
  private:
    double x = 0.0, y = 0.0, z = 0.0;
    double radius = 0.0;
    double E = 0.0;
    art::RandomNumberGenerator::base_engine_t& engine;
    CLHEP::RandFlat randFlat;
  };

  PhotonDiskGun::PhotonDiskGun(const Parameters& conf):
    art::EDProducer(conf),
    x(conf().x()),
    y(conf().y()),
    z(conf().z()),
    radius(conf().radius()),
    E(conf().E()),
    engine(createEngine(art::ServiceHandle<SeedService>()->getSeed())),
    randFlat(engine) {
      if (!(radius > 0.0))
        throw cet::exception("RANGE") << "PhotonDiskGun: radius must be positive, got " << radius << " mm.";
      if (!(E > 0.0))
        throw cet::exception("RANGE") << "PhotonDiskGun: E must be positive, got " << E << " MeV.";
      produces<GenParticleCollection>();
      produces<SpectrumConfig, art::InSubRun>();
    };

  void PhotonDiskGun::produce(art::Event& event) {
    // The fraction of a uniform disk inside radius r is (r/radius)^2, so r = radius*sqrt(u)
    // with u flat gives uniform density per unit area. A flat r would crowd the center.
    const double r = radius * std::sqrt(randFlat.fire());
    const double phi = CLHEP::twopi * randFlat.fire();
    const CLHEP::Hep3Vector pos(x + r*std::cos(phi), y + r*std::sin(phi), z);
    const CLHEP::HepLorentzVector mom(0.0, 0.0, E, E);
    auto output = std::make_unique<GenParticleCollection>();
    output->push_back(GenParticle(PDGCode::gamma, GenId::particleGun, pos, mom, 0.));
    event.put(std::move(output));
  };

  void PhotonDiskGun::endSubRun(art::SubRun& sr) {
    auto config = std::make_unique<SpectrumConfig>();
    sr.put(std::move(config), art::fullSubRun());
  }
}; // end namespace mu2e

DEFINE_ART_MODULE(mu2e::PhotonDiskGun)
