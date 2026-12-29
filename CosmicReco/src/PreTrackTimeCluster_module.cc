//
// Collect the tracker hits in a time window just before each reconstructed track, one TimeCluster per track.
//
// A cosmic muon can knock out an electron that first travels upstream, is turned back by the field gradient and then
// crosses the tracker like an electron from the stopping target. The muon itself crosses the tracker tens of ns before
// that track. LineFinder, run on these time clusters, finds it as a straight line.
//
// Hits are selected on ComboHit::correctedTime relative to the track's t0 (at the tracker middle). Hits with any of the
// HitBackgroundBits set (low-energy electrons, noise) are left out. Tracks with fewer than MinNHits hits in their window
// make no cluster.
//
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "canvas/Utilities/InputTag.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"

#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace mu2e {

  class PreTrackTimeCluster : public art::EDProducer {
    public:
      struct Config {
        using Name = fhicl::Name;
        using Comment = fhicl::Comment;
        fhicl::Atom<art::InputTag> chTag{Name("ComboHitCollection"), Comment("Hits, with their background flags set")};
        fhicl::Sequence<art::InputTag> ksTags{Name("KalSeedCollections"), Comment("Tracks to look before")};
        fhicl::Atom<double> minBefore{Name("MinTimeBefore"), Comment("Latest hit: this long before the track's t0 (ns)")};
        fhicl::Atom<double> maxBefore{Name("MaxTimeBefore"), Comment("Earliest hit: this long before the track's t0 (ns)")};
        fhicl::Atom<unsigned> minNHits{Name("MinNHits"), Comment("Minimum number of hits to make a cluster")};
        fhicl::Atom<double> minMom{Name("MinMomentum"), Comment("Minimum track momentum at t0 (MeV/c)")};
        fhicl::Sequence<std::string> bkgBits{Name("HitBackgroundBits"), Comment("Leave out hits with any of these flags")};
        fhicl::Atom<int> debug{Name("debugLevel"), Comment("Set to 1 for debug prints"), 0};
      };
      using Parameters = art::EDProducer::Table<Config>;
      explicit PreTrackTimeCluster(Parameters const& conf);
      void produce(art::Event& event) override;

    private:
      art::ProductToken<ComboHitCollection> const chToken_;
      std::vector<art::ProductToken<KalSeedCollection>> ksTokens_;
      double const minBefore_;
      double const maxBefore_;
      unsigned const minNHits_;
      double const minMom_;
      StrawHitFlag const bkg_;
      int const debug_;

      // the hits in the window before a track at t0
      TimeCluster hitsBefore(ComboHitCollection const& hits, double t0) const;
  };

  PreTrackTimeCluster::PreTrackTimeCluster(Parameters const& conf) :
    art::EDProducer{conf},
    chToken_{consumes<ComboHitCollection>(conf().chTag())},
    minBefore_{conf().minBefore()},
    maxBefore_{conf().maxBefore()},
    minNHits_{conf().minNHits()},
    minMom_{conf().minMom()},
    bkg_{conf().bkgBits()},
    debug_{conf().debug()}
  {
    if (!(minBefore_ < maxBefore_)) {
      throw cet::exception("CONFIG") << "[PreTrackTimeCluster] MinTimeBefore (" << minBefore_
                                     << ") must be below MaxTimeBefore (" << maxBefore_ << ")\n";
    }
    if (minNHits_ == 0) {
      throw cet::exception("CONFIG") << "[PreTrackTimeCluster] MinNHits must be at least 1\n";
    }
    for (auto const& tag : conf().ksTags()) ksTokens_.push_back(consumes<KalSeedCollection>(tag));
    produces<TimeClusterCollection>();
  }

  void PreTrackTimeCluster::produce(art::Event& event) {
    auto const& hits = *event.getValidHandle(chToken_);
    auto clusters = std::make_unique<TimeClusterCollection>();
    for (auto const& token : ksTokens_) {
      for (auto const& seed : *event.getValidHandle(token)) {
        double t0 = 0.;
        auto const segment = seed.t0Segment(t0);
        if (segment == seed.segments().end() || segment->mom() < minMom_) continue;
        auto cluster = hitsBefore(hits, t0);
        if (debug_ > 0) {
          std::cout << "[PreTrackTimeCluster] " << event.id() << " track at " << t0 << " ns, " << segment->mom()
                    << " MeV/c: " << cluster.nhits() << " hits before it" << std::endl;
        }
        if (cluster.nhits() >= minNHits_) clusters->push_back(std::move(cluster));
      }
    }
    event.put(std::move(clusters));
  }

  TimeCluster PreTrackTimeCluster::hitsBefore(ComboHitCollection const& hits, double t0) const {
    TimeCluster cluster;
    double sum = 0.;
    double sum2 = 0.;
    XYZVectorF pos;
    for (size_t ihit = 0; ihit < hits.size(); ++ihit) {
      auto const& hit = hits[ihit];
      double const before = t0 - hit.correctedTime();
      if (before < minBefore_ || before > maxBefore_ || hit.flag().hasAnyProperty(bkg_)) continue;
      cluster._strawHitIdxs.push_back(StrawHitIndex(ihit));
      cluster._nsh += hit.nStrawHits();
      sum += hit.correctedTime();
      sum2 += hit.correctedTime()*hit.correctedTime();
      pos += hit.pos();
    }
    double const n = cluster.nhits();
    if (n > 0.) {
      double const mean = sum/n;
      cluster._t0 = TrkT0(mean, std::sqrt(std::max(0., sum2/n - mean*mean)/n));
      cluster._pos = pos/n;
    }
    return cluster;
  }

} // namespace mu2e
DEFINE_ART_MODULE(mu2e::PreTrackTimeCluster)
