//
// StepPointMCCopier: copy a StepPointMC collection, writing each selected step `copies` (N) times in a row
// and every other step once, and a std::vector<double> with the weight of each written step: 1/N for a copy,
// 1 otherwise. Used in cosmic stage 2 (Production/JobConfig/cosmic/S2ResamplerSplitMain.fcl): Mu2eG4 makes a
// Geant4 primary of each written step with that weight (inputs.primaryWeights), so each stage-1 e+-/gamma
// above the momentum cut (|p| > minMomentum) enters Geant4 N times with weight 1/N, and FamilySplitSource
// finds the copies by their weight.
//
// An event with more than `maxCopied` selected steps (a shower) is not copied: every step is written once,
// with weight 1. Its particles then count at weight 1, so the sample stays unbiased; it only gains nothing
// there. This bounds the number of families FamilySplitSource makes from one event (at most maxCopied * N).
//
// A step above `maxMomentum` (if set) is not copied either: it is written once, with weight 1. A stage-1 photon of
// 100 GeV copied 14 times makes 14 showers in the calorimeter and can fill an event with millions of particles; one
// such step is rare (a 10 GeV/c cap leaves 96% of the copied energy copied) and gains little from copies.
//
// Both outputs have the instance name of the input, so only the label changes in Mu2eG4 inputs.primaryTag.
// The copies are identical, including their art::Ptr to the stage-1 SimParticle.
//

#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "canvas/Utilities/InputTag.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"

#include "Offline/MCDataProducts/inc/SimParticle.hh"
#include "Offline/MCDataProducts/inc/StepPointMC.hh"

namespace mu2e {

  class StepPointMCCopier : public art::EDProducer {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag> input{Name("input"), Comment("StepPointMC collection")};
      fhicl::Sequence<int> pdgIds{Name("pdgIds"), Comment("PDG ids (of the step's SimParticle) to copy")};
      fhicl::Atom<double> minMomentum{Name("minMomentum"), Comment("[MeV/c] steps with |p| above this are copied")};
      fhicl::Atom<unsigned> copies{Name("copies"), Comment("N >= 2: how many times a selected step is written")};
      fhicl::Atom<unsigned> maxCopied{Name("maxCopied"),
          Comment("an event with more selected steps than this is not copied; 0: no limit")};
      fhicl::Atom<double> maxMomentum{Name("maxMomentum"),
          Comment("[MeV/c] steps with |p| above this are written once, with weight 1; 0: no limit"), 0.};
    };
    using Parameters = art::EDProducer::Table<Config>;

    explicit StepPointMCCopier(Parameters const& conf);
    void produce(art::Event& event) override;
    void endJob() override;

  private:
    art::InputTag input_;
    std::set<int> pdgIds_;
    double minMomentum_;
    unsigned copies_;
    unsigned maxCopied_;
    double maxMomentum_;
    unsigned long nSteps_ = 0, nCopied_ = 0, nEvents_ = 0, nEventsWithCopies_ = 0;
    unsigned long nCapped_ = 0, nCappedSteps_ = 0, nAboveMax_ = 0;
  };

  StepPointMCCopier::StepPointMCCopier(Parameters const& conf)
    : art::EDProducer{conf}
    , input_(conf().input())
    , minMomentum_(conf().minMomentum())
    , copies_(conf().copies())
    , maxCopied_(conf().maxCopied())
    , maxMomentum_(conf().maxMomentum()) {
    for (int id : conf().pdgIds()) { pdgIds_.insert(id); }
    if (copies_ < 2 || pdgIds_.empty() || minMomentum_ < 0. || (maxMomentum_ != 0. && maxMomentum_ <= minMomentum_)) {
      throw cet::exception("CONFIG")
          << "StepPointMCCopier: need copies >= 2, pdgIds, minMomentum >= 0 and maxMomentum 0 or above minMomentum\n";
    }
    consumes<StepPointMCCollection>(input_);
    produces<StepPointMCCollection>(input_.instance());
    produces<std::vector<double>>(input_.instance());
  }

  void StepPointMCCopier::produce(art::Event& event) {
    auto const& steps = *event.getValidHandle<StepPointMCCollection>(input_);
    std::vector<char> selected(steps.size(), 0);
    unsigned long nSel = 0;
    for (size_t i = 0; i < steps.size(); ++i) {
      auto const& s = steps[i];
      if (pdgIds_.count(s.simParticle()->pdgId()) == 0) { continue; }
      const double p = s.momentum().mag();
      if (maxMomentum_ > 0. && p > maxMomentum_) {
        ++nAboveMax_;
      } else if (p > minMomentum_) {
        selected[i] = 1;
        ++nSel;
      }
    }
    const bool capped = maxCopied_ > 0 && nSel > maxCopied_;
    const unsigned n = capped ? 1 : copies_;
    auto out = std::make_unique<StepPointMCCollection>();
    auto weights = std::make_unique<std::vector<double>>();
    out->reserve(steps.size() + nSel * (n - 1));
    weights->reserve(out->capacity());
    for (size_t i = 0; i < steps.size(); ++i) {
      const unsigned k = selected[i] ? n : 1;
      for (unsigned c = 0; c < k; ++c) {
        out->push_back(steps[i]);
        weights->push_back(1. / static_cast<double>(k));
      }
    }
    nSteps_ += steps.size();
    ++nEvents_;
    if (capped) {
      ++nCapped_;
      nCappedSteps_ += nSel;
    } else if (nSel > 0) {
      ++nEventsWithCopies_;
      nCopied_ += nSel;
    }
    event.put(std::move(out), input_.instance());
    event.put(std::move(weights), input_.instance());
  }

  void StepPointMCCopier::endJob() {
    std::cout << "StepPointMCCopier " << moduleDescription().moduleLabel() << ": " << nEvents_ << " events, "
              << nSteps_ << " steps, " << nCopied_ << " written " << copies_ << " times, in " << nEventsWithCopies_
              << " events; " << nCapped_ << " events with more than " << maxCopied_ << " selected steps not copied ("
              << nCappedSteps_ << " steps); " << nAboveMax_ << " steps above " << maxMomentum_
              << " MeV/c written once" << std::endl;
  }

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::StepPointMCCopier)
