// Enforce candidate-level handoff: KinKal sees only the seeds selected by HS.
// Raw parent navigation and TimeCluster pointers are retained by value-copy.
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/RecoDataProducts/inc/TriggerInfo.hh"
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "fhiclcpp/types/Atom.h"
#include <memory>
#include <set>

namespace mu2e {

  class SelectTriggerHelices : public art::EDProducer {

  public:
    struct Config {
      fhicl::Atom<art::InputTag> triggerInfo{fhicl::Name{"triggerInfo"}};
      fhicl::Atom<art::InputTag> sourceSeeds{fhicl::Name{"sourceSeeds"}};
    };

    explicit SelectTriggerHelices(art::EDProducer::Table<Config> const& p) :
        EDProducer{p}, info_(p().triggerInfo()), source_(p().sourceSeeds()) {
      consumes<TriggerInfo>(info_);
      consumes<HelixSeedCollection>(source_);
      produces<HelixSeedCollection>();
    }

    void produce(art::Event& artEvent) override {
      auto filterDecision = artEvent.getValidHandle<TriggerInfo>(info_);
      auto sourceSeeds = artEvent.getValidHandle<HelixSeedCollection>(source_);
      auto selectedSeeds = std::make_unique<HelixSeedCollection>();
      std::set<size_t> copiedSeedKeys;

      // The filter records individual passing seeds. Copy each referenced seed once.
      for (auto const& seedPtr : filterDecision->helixes()) {
        if (seedPtr.isNull() || !seedPtr.isAvailable() || seedPtr.id() != sourceSeeds.id() ||
            seedPtr.key() >= sourceSeeds->size())
          throw cet::exception("RECO")
              << "HS selected an unavailable seed or unexpected source product";
        if (copiedSeedKeys.insert(seedPtr.key()).second)
          selectedSeeds->push_back(*seedPtr);
      }
      artEvent.put(std::move(selectedSeeds));
    }

  private:
    art::InputTag info_, source_;
  };

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::SelectTriggerHelices)
