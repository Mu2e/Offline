// Keep the best passing conversion fit from each straw-hit overlap group.
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"

#include "Offline/RecoDataProducts/inc/KalSeed.hh"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <utility>
#include <vector>

namespace mu2e {

  class SelectTrackRepresentatives : public art::EDProducer {

  public:
    using Name = fhicl::Name;
    using Comment = fhicl::Comment;

    struct Config {
      fhicl::Atom<art::InputTag> groups{Name("groups")};
      fhicl::Sequence<art::InputTag> tracks{Name("tracks"),
                                            Comment("TrackMatching inputs in tie-breaking order")};
      fhicl::Atom<int> pdgId{Name("pdgId"), Comment("Fitted particle hypothesis")};
      fhicl::Atom<unsigned> minActiveHits{Name("minActiveHits")};
      fhicl::Atom<double> minActiveFraction{Name("minActiveFraction")};
      fhicl::Atom<double> minFitConsistency{Name("minFitConsistency")};
      fhicl::Atom<double> minMomentum{Name("minMomentum"),
                                      Comment("Tracker-front momentum, MeV/c")};
      fhicl::Atom<double> maxMomentumError{Name("maxMomentumError"), Comment("MeV/c")};
      fhicl::Atom<double> maxTimeError{Name("maxTimeError"),
                                       Comment("LoopHelix t0 error at tracker front, ns")};
    };

    using Parameters = art::EDProducer::Table<Config>;
    explicit SelectTrackRepresentatives(Parameters const& config);

  private:
    void produce(art::Event& event) override;
    bool passes(KalSeed const& track, unsigned active) const;

    art::ProductToken<KalSeedClusterCollection> groups_;
    std::vector<art::ProductToken<KalSeedCollection>> tracks_;
    int pdgId_;
    unsigned minActiveHits_;
    double minActiveFraction_, minFitConsistency_, minMomentum_, maxMomentumError_, maxTimeError_;
  };

  SelectTrackRepresentatives::SelectTrackRepresentatives(Parameters const& config) :
      art::EDProducer{config}, groups_(consumes<KalSeedClusterCollection>(config().groups())),
      pdgId_(config().pdgId()), minActiveHits_(config().minActiveHits()),
      minActiveFraction_(config().minActiveFraction()),
      minFitConsistency_(config().minFitConsistency()), minMomentum_(config().minMomentum()),
      maxMomentumError_(config().maxMomentumError()), maxTimeError_(config().maxTimeError()) {
    for (auto const& tag : config().tracks())
      tracks_.push_back(consumes<KalSeedCollection>(tag));
    produces<KalSeedPtrCollection>();
  }

  bool SelectTrackRepresentatives::passes(KalSeed const& track, unsigned active) const {
    if (!track.loopHelixFit() || track.particle() != pdgId_ || active < minActiveHits_ ||
        !(active > minActiveFraction_ * track.hits().size() &&
          track.fitConsistency() > minFitConsistency_))
      return false;

    // Use the first forward crossing, as in the conversion quality selection.
    for (auto const& crossing : track.intersections()) {
      if (crossing.surfaceId().id() != SurfaceIdDetail::TT_Front || crossing.momentum3().Z() <= 0)
        continue;
      return crossing.mom() > minMomentum_ && crossing.momerr() < maxMomentumError_ &&
             std::sqrt(crossing.loopHelix().paramVar(KinKal::LoopHelix::t0_)) < maxTimeError_;
    }
    return false;
  }

  void SelectTrackRepresentatives::produce(art::Event& event) {
    auto groups = event.getValidHandle(groups_);
    auto selected = std::make_unique<KalSeedPtrCollection>();

    // A transitive overlap can add a fit late in a group. Break ties in input
    // collection and fit order, independent of the matcher's traversal.
    std::map<art::ProductID, size_t> order;
    for (size_t i = 0; i < tracks_.size(); ++i)
      order.emplace(event.getValidHandle(tracks_[i]).id(), i);
    auto position = [&](KalSeedPtr const& ptr) {
      return std::make_pair(order.at(ptr.id()), ptr.key());
    };

    for (auto const& group : *groups) {
      KalSeedPtr best;
      unsigned bestActive = 0;
      for (auto const& ptr : group) {
        // The Offline quality study counts resolved or null-ambiguity straw states.
        unsigned active =
            std::count_if(ptr->hits().begin(), ptr->hits().end(), [](auto const& hit) {
              return hit.strawHitState() > WireHitState::inactive;
            });
        if (!passes(*ptr, active))
          continue;
        if (best.isNull() || active > bestActive ||
            (active == bestActive && position(ptr) < position(best))) {
          best = ptr;
          bestActive = active;
        }
      }
      if (best.isNonnull())
        selected->push_back(best);
    }
    event.put(std::move(selected));
  }

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::SelectTrackRepresentatives)
