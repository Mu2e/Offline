// Regression checks for the ordinary JointHelixFinder output. See jointSeedCheck.fcl.
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/TrkPatRec/inc/StrawHelixQuality.hh"
#include <iostream>
#include <set>
#include <stdexcept>

namespace mu2e {

  class JointSeedCheck : public art::EDAnalyzer {
  public:
    explicit JointSeedCheck(fhicl::ParameterSet const& p) : EDAnalyzer(p) {}

    void analyze(art::Event const& event) override {
      auto seeds = [&](char const* tag) {
        return event.getValidHandle<HelixSeedCollection>(art::InputTag(tag));
      };
      auto source = event.getValidHandle<TimeClusterCollection>(art::InputTag("SharedRawTC"));
      if (!seeds("Zero")->empty()) throw std::runtime_error("zero limit ignored");

      // The reference runs only the first search. Match by pulses because a
      // detached seed now points to a different, straw-only time cluster.
      std::multiset<Pulses> first;
      for (auto const& seed : *seeds("First")) first.insert(pulses(seed));
      std::set<art::Ptr<CaloCluster>> owners;
      for (auto const& seed : *seeds("One")) {
        auto found = first.find(pulses(seed));
        if (found == first.end()) throw std::runtime_error("extra seed at limit one");
        first.erase(found);
        if (!seed.timeCluster().isAvailable()) throw std::runtime_error("lost time cluster");
        if (seed.timeCluster().id() != source.id()) ++detached_;
        auto const& cc = seed.caloCluster();
        if (cc.isNonnull() && !owners.insert(cc).second)
          throw std::runtime_error("two ordinary seeds claim one calorimeter cluster");
      }

      // With one mode per search a pair from one time cluster needs both
      // searches. Require a case where the first passes and the second fails.
      std::set<Pulses> passing;
      for (auto const& seed : *seeds("Strict")) {
        auto q = strawHelixQuality(seed, 9.001);
        if (!q || q->coreHits < 12) throw std::runtime_error("quality cut ignored");
        passing.insert(pulses(seed));
      }
      auto two = seeds("Two");
      for (auto i = two->begin(); i != two->end(); ++i) {
        if (!passing.count(pulses(*i))) continue;
        for (auto j = i+1; j != two->end(); ++j) {
          if (i->timeCluster() != j->timeCluster()) continue;
          ++pairs_;
          if (j->hits().size() < 12) ++rejected_;
        }
      }
    }

    void endJob() override {
      std::cout << "JointSeedCheck detached=" << detached_ << " pairs=" << pairs_
                << " short seconds=" << rejected_ << '\n';
      if (!detached_ || !rejected_) throw std::runtime_error("insufficient test coverage");
    }

  private:
    using Pulses = ComboHitCollection::SHIV;
    static Pulses pulses(HelixSeed const& seed) {
      Pulses ids;
      seed.hits().fillStrawHitIndices(ids, StrawIdMask::uniquestraw);
      return ids;
    }

    unsigned detached_ = 0, pairs_ = 0, rejected_ = 0;
  };
}

DEFINE_ART_MODULE(mu2e::JointSeedCheck)
