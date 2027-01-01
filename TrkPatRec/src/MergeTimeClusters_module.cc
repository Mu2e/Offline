///////////////////////////////////////////////////////////////////////////////
// MergeTimeClusters: concatenate several TimeClusterCollections that all index the same combo hit
// collection (e.g. tracker and calorimeter time-peak clusters built on the same panel combo hits),
// dropping clusters with fewer than minHits hits and clusters whose hit set equals one already
// kept (earlier collections have priority). The output keeps the combo hit indices of the common
// collection, unlike SharedRawTC, which is expanded to single straws.
// All input collections MUST index one and the same combo hit collection: a TimeCluster stores only
// indices, so this module cannot check it. The downstream reader (e.g. GNNHelixFinder) is configured with
// that combo hit collection and reports hit indices beyond its size.
///////////////////////////////////////////////////////////////////////////////
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include <algorithm>
#include <memory>
#include <set>
#include <vector>

namespace mu2e {
  class MergeTimeClusters : public art::EDProducer {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Sequence<art::InputTag> tags {Name("timeClusterTags"), Comment("collections to merge, in priority order")};
      fhicl::Atom<unsigned> minHits {Name("minHits"), Comment("drop clusters with fewer combo hits"), 1};
    };
    using Parameters = art::EDProducer::Table<Config>;
    explicit MergeTimeClusters(const Parameters& conf) : art::EDProducer{conf}, _tags(conf().tags()), _minHits(conf().minHits()) {
      for (const auto& t : _tags) consumes<TimeClusterCollection>(t);
      produces<TimeClusterCollection>();
    }
    void produce(art::Event& event) override {
      auto out = std::make_unique<TimeClusterCollection>();
      std::set<std::vector<StrawHitIndex>> seen;
      for (const auto& t : _tags) {
        const auto& col = *event.getValidHandle<TimeClusterCollection>(t);
        for (const auto& tc : col) {
          if (tc.hits().size() < _minHits) continue;
          auto h = tc.hits();
          std::sort(h.begin(), h.end());
          if (!seen.insert(h).second) continue;
          out->push_back(tc);
        }
      }
      event.put(std::move(out));
    }
  private:
    std::vector<art::InputTag> _tags;
    unsigned _minHits;
  };
}
DEFINE_ART_MODULE(mu2e::MergeTimeClusters)
